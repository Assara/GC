#pragma once
#include <cstdlib>
#include "Serialization.hpp"
#include "Filesystem.hpp"
#if defined(__x86_64__)
#include <nmmintrin.h>
#endif

namespace gc_io {
inline std::uint32_t crc32c_software(std::uint32_t crc,const unsigned char* data,std::size_t size) {
    static const auto table=[] {
        std::array<std::uint32_t,256> t{};
        for(std::uint32_t i=0;i<256;++i){auto c=i;for(int j=0;j<8;++j)c=(c>>1)^((c&1)?0x82f63b78U:0);t[i]=c;}
        return t;
    }();
    for(std::size_t i=0;i<size;++i)crc=(crc>>8)^table[(crc^data[i])&255];return crc;
}
#if defined(__x86_64__)
__attribute__((target("sse4.2"))) inline std::uint32_t crc32c_hardware(std::uint32_t crc,const unsigned char* data,std::size_t size) {
    while(size>=8){std::uint64_t x;std::memcpy(&x,data,8);crc=_mm_crc32_u64(crc,x);data+=8;size-=8;}
    while(size--){crc=_mm_crc32_u8(crc,*data++);}return crc;
}
#endif
inline std::uint32_t crc32c_update(std::uint32_t crc,const void* data,std::size_t size) {
    const auto* bytes=static_cast<const unsigned char*>(data);
#if defined(__x86_64__)
    if(__builtin_cpu_supports("sse4.2"))return crc32c_hardware(crc,bytes,size);
#endif
    return crc32c_software(crc,bytes,size);
}
inline std::uint32_t crc32c(const void* data,std::size_t size) {
    return ~crc32c_update(~0U,data,size);
}

inline std::uint32_t file_checksum(const input& in,std::size_t size) {
    std::array<unsigned char,65536> buffer;
    std::uint32_t crc=~0U;
    for(std::size_t offset=0;offset<size;) {
        const auto count=std::min(buffer.size(),size-offset);
        in.read_at(buffer.data(),count,offset);
        crc=crc32c_update(crc,buffer.data(),count);offset+=count;
    }
    return ~crc;
}
// Only file publication and integrity live here. Object layouts use Serialization.hpp.
class checkpoint_output : public output {
    std::filesystem::path path_;
public:
    explicit checkpoint_output(const std::filesystem::path& path)
        :output(path.string()+".tmp"),path_(path) {
        if(!*this)std::abort();
        header(*this,"GCCheckpoint",{1});
    }
    void finish() {
        flush();
        { input in(path_.string()+".tmp");write_word(*this,file_checksum(in,in.size())); }
        sync();close();gc_io::rename(path_.string()+".tmp",path_);
    }
};
class checkpoint_input : public input {
    std::size_t payload_end_;
public:
    explicit checkpoint_input(const std::filesystem::path& path)
        :input(path),payload_end_(size()>=8?size()-8:0) {
        if(!*this || size()<8)std::abort();
        unsigned char bytes[8];read_at(bytes,8,payload_end_);
        std::uint64_t saved=0;
        for(unsigned i=0;i<8;++i)saved|=std::uint64_t(bytes[i])<<(8*i);
        if(saved!=file_checksum(*this,payload_end_))std::abort();
        header(*this,"GCCheckpoint",{1});
    }
    void finish() const {
        if(tellg()!=payload_end_)std::abort();
    }
};
} // namespace gc_io
