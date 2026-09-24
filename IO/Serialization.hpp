#pragma once
#include "File.hpp"
#include <array>
#include <bit>
#include <concepts>
#include <initializer_list>

namespace gc_io {
template<class T>
concept Serializable = requires(const T& value, output& out) {
    { T::serialize_header(out) } -> std::same_as<void>;
    { value.serialize_raw(out) } -> std::same_as<void>;
};
template<class T>
concept Deserializable = requires(input& in) {
    { T::deserialize_header(in) } -> std::same_as<void>;
    { T::deserialize_raw(in) } -> std::same_as<T>;
};

// Header words and container counts are always unsigned little-endian 64-bit.
inline void write_word(output& out, std::uint64_t value) {
    unsigned char bytes[8];
    for(unsigned i=0;i<8;++i)bytes[i]=value>>(8*i);
    out.write(reinterpret_cast<const char*>(bytes),8);
}
inline void read_bytes(input& in, void* data, std::size_t size) {
    if(!in.read(static_cast<char*>(data),size))fail("truncated serialized object");
}
inline std::uint64_t read_word(input& in) {
    unsigned char bytes[8];read_bytes(in,bytes,8);
    std::uint64_t value=0;
    for(unsigned i=0;i<8;++i)value|=std::uint64_t(bytes[i])<<(8*i);
    return value;
}
inline constexpr std::uint64_t native_byte_order = std::endian::native==std::endian::little ? 0 : 1;

// Stable type identifier followed by a fixed list of version/encoding parameters.
inline void write_header(output& out, std::string_view type,
                         std::initializer_list<std::uint64_t> parameters) {
    write_word(out,type.size());out.write(type.data(),type.size());
    write_word(out,parameters.size());
    for(auto value:parameters)write_word(out,value);
}
inline void check_header(input& in, std::string_view type,
                         std::initializer_list<std::uint64_t> parameters) {
    if(read_word(in)!=type.size())fail("serialized class mismatch");
    std::array<char,64> bytes;
    for(std::size_t offset=0;offset<type.size();) {
        const auto count=std::min(bytes.size(),type.size()-offset);
        read_bytes(in,bytes.data(),count);
        if(std::memcmp(bytes.data(),type.data()+offset,count))fail("serialized class mismatch");
        offset+=count;
    }
    if(read_word(in)!=parameters.size())fail("serialized header mismatch");
    for(auto expected:parameters)
        if(read_word(in)!=expected)fail("serialized parameter/version/encoding mismatch");
}

template<Serializable T> void serialize(output& out, const T& value) {
    T::serialize_header(out);value.serialize_raw(out);
}
template<Deserializable T> T deserialize(input& in) {
    T::deserialize_header(in);return T::deserialize_raw(in);
}
} // namespace gc_io
