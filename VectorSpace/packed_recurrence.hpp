#pragma once
#include <limits>
#include <span>
#include <cstdlib>
#include "Field.hpp"
#include "OwnedArray.hpp"
#include "IO/Checkpoint.hpp"

namespace VectorSpace::block_wiedemann_detail {
inline std::size_t recurrence_product(std::size_t a,std::size_t b) {
    if(b && a>std::numeric_limits<std::size_t>::max()/b)
        std::abort();
    return a*b;
}

// Fixed capacity, allocated at setup. Appending returns the next contiguous block.
template<Field K>
class packed_moments {
    std::size_t block_,used_=0;
    OwnedArray<K> values_;
public:
    packed_moments(std::size_t block,std::size_t capacity)
        :block_(block),values_(recurrence_product(recurrence_product(block,block),capacity)) {
        if(!block)std::abort();
    }
    std::size_t block_size() const {return block_;}
    std::size_t size() const {return used_;}
    std::size_t capacity() const {return values_.size()/(block_*block_);}
    const K* data() const {return values_.data();}
    std::span<K> operator[](std::size_t t) {return {values_.data()+t*block_*block_,block_*block_};}
    std::span<const K> operator[](std::size_t t) const {return {values_.data()+t*block_*block_,block_*block_};}
    std::span<K> append() {
        if(used_==capacity())std::abort();
        return (*this)[used_++];
    }
    template<class Stream>
    static void serialize_header(Stream& io) {
        gc_io::header(io,"packed_moments",{1});
        K::serialize_header(io);
    }
    void serialize_raw(gc_io::output& out) const {
        gc_io::write_word(out,block_);gc_io::write_word(out,used_);
        gc_io::write_block<K>(out,"projected-sequence",std::span<const K>(values_.data(),used_*block_*block_),used_*block_,block_);
    }
    void deserialize_raw(gc_io::input& in) {
        gc_io::expect_word(in,block_);const auto used=gc_io::read_word(in);
        if(used>capacity())std::abort();
        gc_io::read_block<K>(in,"projected-sequence",std::span<K>(values_.data(),used*block_*block_),used*block_,block_);
        used_=used;
    }
    std::size_t allocated_bytes() const {return values_.size()*sizeof(K);}
};

// One coefficient slab, one small degree array. Each row has a fixed stride;
// coefficient access is base + row*stride + power*block, with no row pointers.
template<Field K>
class packed_generator {
    OwnedArray<std::size_t> degrees_;
    OwnedArray<K> values_;
public:
    packed_generator(std::size_t block,std::size_t max_degree)
        :degrees_(block),values_(recurrence_product(recurrence_product(block,block),max_degree+1)) {
        if(!block || max_degree==std::numeric_limits<std::size_t>::max())
            std::abort();
    }
    std::size_t size() const {return degrees_.size();}
    std::size_t degree(std::size_t row) const {return degrees_[row];}
    std::size_t max_degree() const {return values_.size()/size()/size()-1;}
    void set_degree(std::size_t row,std::size_t degree) {
        if(degree>max_degree())std::abort();
        degrees_[row]=degree;
    }
    std::span<K> coefficient(std::size_t row,std::size_t power) {
        return {values_.data()+row*(max_degree()+1)*size()+power*size(),size()};
    }
    std::span<const K> coefficient(std::size_t row,std::size_t power) const {
        return {values_.data()+row*(max_degree()+1)*size()+power*size(),size()};
    }
    std::span<const K> row(std::size_t r) const {
        return {coefficient(r,0).data(),(degree(r)+1)*size()};
    }
    template<class Stream>
    static void serialize_header(Stream& io) {
        gc_io::header(io,"packed_generator",{1});
        K::serialize_header(io);
    }
    void serialize_raw(gc_io::output& out) const {
        gc_io::write_word(out,size());
        for(std::size_t r=0;r<size();++r) {
            gc_io::write_word(out,degree(r));gc_io::write_block<K>(out,"final-recurrence-row",row(r),degree(r)+1,size());
        }
    }
    void deserialize_raw(gc_io::input& in) {
        gc_io::expect_word(in,size());
        for(std::size_t r=0;r<size();++r) {
            const auto d=gc_io::read_word(in);set_degree(r,d);
            gc_io::read_block<K>(in,"final-recurrence-row",std::span<K>(coefficient(r,0).data(),(d+1)*size()),d+1,size());
        }
    }
    const K* data() const {return values_.data();}
    std::size_t allocated_bytes() const {return values_.size()*sizeof(K)+degrees_.size()*sizeof(std::size_t);}
};
}
