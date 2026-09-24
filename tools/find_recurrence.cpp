#include "IO/Text.hpp"
#include "IO/File.hpp"
#include <cstdlib>
#include <chrono>
#include <iostream>
#include "types.hpp"
#include "VectorSpace/divide_conquer_generator.hpp"
#include "VectorSpace/recurrence_sequence.hpp"
using namespace VectorSpace::block_wiedemann_detail;
using K=fieldType;
int main(int argc,char** argv) {
    {
        if(argc<3 || argc>5)std::abort();
        const bool resume=argc>=4;
        if(resume && std::string(argv[3])!="--resume")std::abort();
        const int threads=argc==5?gc_io::number<int>(argv[4]):8;
        auto input=recurrence_sequence<K>::load(argv[1]);
        divide_conquer_generator<K> finder(input.moments,input.training,threads);
        const std::filesystem::path checkpoint=std::string(argv[2])+".state";
        if(resume) {
            gc_io::checkpoint_input in(checkpoint);gc_io::deserialize_into(in,finder);in.finish();
            std::cout<<"resumed processed="<<finder.processed_terms()<<"/"<<input.training<<std::endl;
        }
        const auto save=[&] {
            gc_io::checkpoint_output out(checkpoint);gc_io::serialize(out,finder);out.finish();
        };
        save();
        std::cout<<"workspace_bytes="<<finder.allocated_bytes()<<" checkpoint="<<checkpoint<<std::endl;
        auto saved=std::chrono::steady_clock::now(),reported=saved;
        while(!finder.complete()) {
            finder.step();const auto now=std::chrono::steady_clock::now();
            if(now-reported>=std::chrono::seconds(5) || finder.complete()) {
                std::cout<<"PM-Basis leaf terms "<<finder.processed_terms()<<"/"<<input.training
                    <<" construction_complete="<<finder.complete()<<std::endl;reported=now;
            }
            if(now-saved>=std::chrono::seconds(60) || finder.complete()) {
                save();saved=std::chrono::steady_clock::now();
            }
        }
        packed_generator<K> result(input.moments.block_size(),input.training/2);
        if(!finder.generator(result))std::abort();
        gc_io::checkpoint_output out(argv[2]);gc_io::serialize(out,result);out.finish();
        std::cout<<"validated recurrence saved to "<<argv[2]<<std::endl;
    }
}
