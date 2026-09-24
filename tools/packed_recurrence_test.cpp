#include "IO/Filesystem.hpp"
#include "tests/ProcessChecks.hpp"
#include <cstdlib>
#include <cassert>
#include <iostream>
#include "IO/File.hpp"
#include <sstream>
#include "GraphHomology/ContractionMatrices.hpp"
#include "VectorSpace/block_wiedemann.hpp"
using K=fieldType;
using namespace VectorSpace::block_wiedemann_detail;
void fill(packed_moments<K>& moments,std::size_t end) {
    while(moments.size()<end) {
        auto t=moments.size();auto moment=moments.append();
        for(std::size_t a=0;a<7;++a) {
            K power=1;for(std::size_t i=0;i<t;++i)power*=K(a+1);
            for(std::size_t i=0;i<2;++i)for(std::size_t j=0;j<2;++j)
                moment[i*2+j]+=K((a+1)*(i+1)+3)*power*K((a+2)*(j+1)+1);
        }
    }
}
int main() {
    const auto directory=std::filesystem::path("build")/("checkpoint_test_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    gc_io::create_directories(directory);
    using namespace gc_io;
    assert(crc32c("123456789",9)==0xe3069283U);
    assert(~crc32c_software(~0U,reinterpret_cast<const unsigned char*>("123456789"),9)==0xe3069283U);
    const auto matrix_check=[&]<class Coefficient>() {
        using Matrix=GraphHomology::ContractionMatrixStorage<VectorSpace::OwnedArray,Coefficient>;
        Matrix matrix;matrix.rows=3;
        matrix.offsets=VectorSpace::OwnedArray<std::size_t>(3);
        matrix.offsets[1]=1;matrix.offsets[2]=2;
        matrix.row_indices=VectorSpace::OwnedArray<std::uint32_t>(2);matrix.row_indices[1]=2;
        matrix.coefficients=VectorSpace::OwnedArray<Coefficient>(2);
        matrix.coefficients[0]=-2;matrix.coefficients[1]=3;
        const auto file=directory/("matrix"+std::to_string(sizeof(Coefficient))+".bin");
        {gc_io::checkpoint_output out(file);gc_io::serialize(out,matrix);out.finish();}
        gc_io::checkpoint_input in(file);auto restored=gc_io::deserialize<Matrix>(in);in.finish();
        assert(restored.rows==3 && restored.columns()==2);
        assert(std::ranges::equal(matrix.offsets,restored.offsets));
        assert(std::ranges::equal(matrix.row_indices,restored.row_indices));
        assert(std::ranges::equal(matrix.coefficients,restored.coefficients));
    };
    matrix_check.operator()<std::int8_t>();matrix_check.operator()<std::int32_t>();
    // An interrupted replacement must leave the previously published file intact.
    const auto publication=directory/"publication.bin";
    {checkpoint_output out(publication);write_word(out,7);out.finish();}
    assert(test_support::fails([&] {
        checkpoint_output out(publication);write_word(out,8);out.flush();
        std::abort();
    }));
    {checkpoint_input in(publication);assert(read_word(in)==7);in.finish();}
    {checkpoint_output out(publication);write_word(out,9);out.finish();}
    {checkpoint_input in(publication);assert(read_word(in)==9);in.finish();}
    assert(test_support::fails([&] {checkpoint_input in(publication);in.finish();}));
    assert(test_support::fails([&] {
        checkpoint_input in(publication);read_word(in);read_word(in);in.finish();
    }));
    // Correct checksum and payload, but incompatible coefficient width.
    {
        bool rejected=false;
        rejected = test_support::fails([&] {
            gc_io::checkpoint_input in(directory/"matrix1.bin");
            using Wide=GraphHomology::ContractionMatrixStorage<VectorSpace::OwnedArray,std::int32_t>;
            auto matrix=gc_io::deserialize<Wide>(in);
        });
        assert(rejected);
    }
    const auto path=directory/"working.bin";
    {
        packed_moments<K> moments(2,10);fill(moments,8);
        minimal_generator_state<K> state(moments,2);state.process_up_to(6);
        gc_io::checkpoint_output out(path);gc_io::serialize(out,moments);gc_io::serialize(out,state);out.finish();
    } // Release the small allocation before creating the larger one.
    packed_moments<K> restored(2,24);
    minimal_generator_state<K> state(restored,2);
    {gc_io::checkpoint_input in(path);gc_io::deserialize_into(in,restored);gc_io::deserialize_into(in,state);in.finish();}
    assert(restored.size()==8 && state.processed_terms()==6);
    const auto bytes=state.allocated_bytes();const auto* data=restored.data();
    fill(restored,24);state.process_up_to(16);
    assert(bytes==state.allocated_bytes() && restored.data()==data);
    assert(restored[1].data()==restored[0].data()+4);
    packed_generator<K> result(2,12);
    assert(state.generator(result));
    assert(result.coefficient(1,0).data()==result.data()+26);
    packed_moments<K> reference(2,24);fill(reference,24);
    auto expected=minimal_generator(reference,2,16);
    assert(expected);
    for(std::size_t r=0;r<2;++r)assert(std::ranges::equal(result.row(r),expected->row(r)));
    {gc_io::checkpoint_output out(directory/"final.bin");gc_io::serialize(out,result);out.finish();}
    packed_generator<K> loaded(2,30);
    {gc_io::checkpoint_input in(directory/"final.bin");gc_io::deserialize_into(in,loaded);in.finish();}
    for(std::size_t r=0;r<2;++r)assert(std::ranges::equal(result.row(r),loaded.row(r)));
    // Damage header metadata, then the checksum, and reject both.
    for(bool metadata:{true,false}) {
        const auto bad=directory/(metadata?"bad_type.bin":"bad_checksum.bin");
        gc_io::copy_file(path,bad);
        {
            std::vector<unsigned char> bytes;
            {gc_io::input file(bad);assert(file);auto data=file.contents();bytes.assign(data.begin(),data.end());}
            bytes[metadata?24:bytes.size()-1]=0xff;
            gc_io::output file(bad);
            if(metadata) {
                file.write(reinterpret_cast<const char*>(bytes.data()),bytes.size()-8);
                gc_io::write_word(file,crc32c(bytes.data(),bytes.size()-8));
            } else file.write(reinterpret_cast<const char*>(bytes.data()),bytes.size());
            file.close();
        }
        bool rejected=false;
        rejected = test_support::fails([&] {gc_io::checkpoint_input in(bad);gc_io::deserialize_into(in,restored);gc_io::deserialize_into(in,state);in.finish();});
        assert(rejected);
    }
    // Valid checksum and dimensions, but the block has a different field header.
    {
        gc_io::checkpoint_output out(directory/"bad_vector_field.bin");
        const Z4294967291 value=1;
        gc_io::write_block<Z4294967291>(out,"current-krylov",std::span(&value,1),1,1);
        out.finish();
    }
    bool rejected=false;
    rejected = test_support::fails([&] {
        gc_io::checkpoint_input in(directory/"bad_vector_field.bin");K value;
        gc_io::read_block<K>(in,"current-krylov",std::span<K>(&value,1),1,1);in.finish();
    });
    assert(rejected);
    // Exercise the real solver: exhaust capacity, release, resume with more RAM.
    using Solver=VectorSpace::block_wiedemann_solver<K>;
    test_support::shared_counter uninterrupted_calls, resumed_calls;
    auto apply=[&](std::size_t& calls){return [&calls](auto in,auto out,std::size_t b){
        ++calls;for(std::size_t i=0;i<64;++i)for(std::size_t j=0;j<b;++j)
            out[i*b+j]=i<63 ? K(i+1)*in[i*b+j] : K{};
    };};
    for(bool online:{false,true}) {
        Solver::options config{2,1,8,17,1};config.sequence_capacity=140;
        config.incremental_recurrence=online;
        auto full=Solver::from_square_operator(64,apply(uninterrupted_calls),config).nullspace();
        config.sequence_capacity=12;config.checkpoint_path=directory/(online?"online.bin":"batch.bin");
        bool exhausted=false;
        exhausted = test_support::fails([&] {auto partial=Solver::from_square_operator(64,apply(resumed_calls),config).nullspace();});
        assert(exhausted && gc_io::exists(config.checkpoint_path));
        config.sequence_capacity=140;config.resume_checkpoint=true;
        auto resumed=Solver::from_square_operator(64,apply(resumed_calls),config).nullspace();
        assert(full.complete && resumed.complete && full.basis==resumed.basis);
    }
    assert(resumed_calls==uninterrupted_calls+2); // Only restart's initial B*V is repeated.
    // Interrupt Horner evaluation, including a later attempt with accepted vectors.
    for(std::size_t stop_attempt:{1,2}) {
        Solver::options config{2,1,8,17,1};config.sequence_capacity=140;
        test_support::shared_counter complete_calls, split_calls;
        std::size_t horner_calls=0;
        std::ostringstream log;config.log=&log;
        bool interrupt=false;
        const auto snapshot=directory/("reconstruction"+std::to_string(stop_attempt));
        auto operation=[&](std::size_t& calls) {return [&calls,&interrupt,&horner_calls,&log,&snapshot,stop_attempt](auto in,auto out,std::size_t b) {
            if(interrupt && gc_io::exists(snapshot.string()+".reconstruction")
                && log.str().find("nullspace attempt "+std::to_string(stop_attempt)+"/")!=std::string::npos
                && log.str().find("Horner reconstruction",log.str().find("nullspace attempt "+std::to_string(stop_attempt)+"/"))!=std::string::npos
                && ++horner_calls==4)std::abort();
            ++calls;
            for(std::size_t i=0;i<64;++i)for(std::size_t j=0;j<b;++j)
                out[i*b+j]=i<59 ? K(i+1)*in[i*b+j] : K{};
        };};
        auto full=Solver::from_square_operator(64,operation(complete_calls),config).nullspace();
        assert(full.complete && full.basis.size()==5);
        log.str("");log.clear();config.checkpoint_path=snapshot;
        config.reconstruction_checkpoint_seconds=0;interrupt=true;
        bool interrupted=false;
        interrupted = test_support::fails([&] {auto partial=Solver::from_square_operator(64,operation(split_calls),config).nullspace();});
        assert(interrupted);interrupt=false;config.resume_checkpoint=true;
        const auto prior_log=log.str().size();
        auto resumed=Solver::from_square_operator(64,operation(split_calls),config).nullspace();
        assert(resumed.complete && resumed.basis==full.basis);
        assert(log.str().substr(prior_log).find("reconstruction resumed")!=std::string::npos);
        assert(split_calls==complete_calls+1); // Only the saved-operator check repeats.
        // A completed Horner checkpoint also reloads without an extra Horner step.
        auto again=Solver::from_square_operator(64,operation(split_calls),config).nullspace();
        assert(again.complete && again.basis==full.basis);
    }
    // A rank-only process hands its validated recurrence to a fresh solver.
    for(bool wide:{false,true}) {
        Solver::options config{4,1,8,17,1};config.sequence_capacity=140;
        std::ostringstream log;config.log=&log;
        const auto forward=[](auto in,auto out,std::size_t b) {
            for(std::size_t i=0;i<out.size()/b;++i)for(std::size_t j=0;j<b;++j)
                out[i*b+j]=i<29 ? K(i+1)*in[i*b+j] : K{};
        };
        auto make=[&]{return wide ? Solver(31,32,forward,forward,config)
            : Solver::from_square_operator(32,forward,config);};
        auto full=make().nullspace();assert(full.complete);
        config.checkpoint_path=directory/(wide?"wide-rank":"square-rank");
        auto rank=make().rank();assert(rank.rank==29 && rank.nullity==3);
        assert(gc_io::exists(config.checkpoint_path.string()+".rank"));
        config.resume_checkpoint=true;log.str("");log.clear();
        auto solver=make();auto resumed=solver.nullspace();
        assert(resumed.complete && resumed.basis==full.basis);
        assert(log.str().find("rank handoff loaded")!=std::string::npos);
        assert(solver.sequence_stats.sequences==0); // No repeated Krylov or recurrence.
        assert(log.str().find("rank trial")==std::string::npos);
        const auto again=make().rank();assert(again.rank==rank.rank);
        config.seed++;
        bool rejected=false;
        rejected = test_support::fails([&] {auto incompatible=make().rank();});
        assert(rejected);
    }
    // Interrupt after durable saves throughout the production sequence path.
    for(const std::string phase:{"krylov","recurrence","validation","validation-complete"}) {
        Solver::options config{2,1,8,17,1};config.sequence_capacity=140;
        test_support::shared_counter full_calls, split_calls;
        std::size_t saves=0;
        auto full=Solver::from_square_operator(64,apply(full_calls),config).nullspace();
        config.checkpoint_path=directory/("periodic-"+phase);config.checkpoint_seconds=0;
        config.on_checkpoint=[&](std::string_view saved_phase) {
            if(saved_phase==phase && ++saves==(phase=="validation-complete"?1:3))std::abort();
        };
        bool interrupted=false;
        interrupted = test_support::fails([&] {auto partial=Solver::from_square_operator(64,apply(split_calls),config).nullspace();});
        assert(interrupted);config.on_checkpoint={};config.resume_checkpoint=true;
        auto resumed=Solver::from_square_operator(64,apply(split_calls),config).nullspace();
        assert(resumed.complete && resumed.basis==full.basis);
        assert(split_calls==full_calls+1); // Only the starting-block consistency check.
    }
    // A later nullspace block has its own sequence checkpoint and can resume
    // even when an earlier completed reconstruction checkpoint also exists.
    {
        Solver::options config{2,1,8,17,1};config.sequence_capacity=140;
        const auto operation=[](auto in,auto out,std::size_t b){
            for(std::size_t i=0;i<64;++i)for(std::size_t j=0;j<b;++j)
                out[i*b+j]=i<59 ? K(i+1)*in[i*b+j] : K{};
        };
        auto full=Solver::from_square_operator(64,operation,config).nullspace();
        config.checkpoint_path=directory/"later-sequence";config.checkpoint_seconds=0;
        std::ostringstream log;config.log=&log;std::size_t saves=0;
        config.on_checkpoint=[&](std::string_view phase){
            if(phase=="krylov" && log.str().find("nullspace attempt 2/")!=std::string::npos && ++saves==3)
                std::abort();
        };
        bool interrupted=false;
        interrupted = test_support::fails([&] {auto partial=Solver::from_square_operator(64,operation,config).nullspace();});
        assert(interrupted);config.on_checkpoint={};config.resume_checkpoint=true;
        log.str("");log.clear();
        auto resumed=Solver::from_square_operator(64,operation,config).nullspace();
        assert(resumed.complete && resumed.basis==full.basis);
        assert(log.str().find("checkpoint resumed moments=3")!=std::string::npos);
    }
    // Restore in the middle of validation, preserving already checked batches.
    {
        packed_moments<K> moments(2,520);fill(moments,520);
        minimal_generator_state<K> state(moments,2);state.process_up_to(512);
        packed_generator<K> generator(2,256);
        const auto path=directory/"validation-progress.bin";
        bool interrupted=false;
        interrupted = test_support::fails([&] {
            state.generator(generator,[&](auto done,auto total){
                if(done && done<total) {
                    gc_io::checkpoint_output out(path);gc_io::serialize(out,state);out.finish();
                    std::abort();
                }
            });
        });
        assert(interrupted);
        minimal_generator_state<K> restored(moments,2);
        {gc_io::checkpoint_input in(path);gc_io::deserialize_into(in,restored);in.finish();}
        bool first=true;
        assert(restored.generator(generator,[&](auto done,auto){
            if(done && first){assert(done>256);first=false;}
        }));
        assert(!first);
    }
    std::cout << "Packed storage, larger-capacity restore, type/field/checksum rejection and all-stage periodic resume passed\n";
}
