#pragma once
#include <cstdlib>
#include "File.hpp"
#include <array>
#include <bit>
#include <concepts>
#include <initializer_list>
#include <span>

namespace gc_io {
template<class T,class Stream>
concept HeaderFor = requires(Stream& io) { { T::serialize_header(io) } -> std::same_as<void>; };

template<class T>
concept Serializable = HeaderFor<T,output> && requires(const T& value, output& out) {
    { value.serialize_raw(out) } -> std::same_as<void>;
};
template<class T>
concept Deserializable = HeaderFor<T,input> && requires(input& in) {
    { T::deserialize_raw(in) } -> std::same_as<T>;
};

// Header words and container counts are always unsigned little-endian 64-bit.
inline void write_word(output& out, std::uint64_t value) {
    unsigned char bytes[8];
    for(unsigned i=0;i<8;++i)bytes[i]=value>>(8*i);
    out.write(reinterpret_cast<const char*>(bytes),8);
}
inline void read_bytes(input& in, void* data, std::size_t size) {
    if(!in.read(static_cast<char*>(data),size))std::abort();
}
inline std::uint64_t read_word(input& in) {
    unsigned char bytes[8];read_bytes(in,bytes,8);
    std::uint64_t value=0;
    for(unsigned i=0;i<8;++i)value|=std::uint64_t(bytes[i])<<(8*i);
    return value;
}
inline constexpr std::uint64_t native_byte_order = std::endian::native==std::endian::little ? 0 : 1;

// Stable type identifier followed by a fixed list of version/encoding parameters.
inline void header(output& out, std::string_view type,
                         std::initializer_list<std::uint64_t> parameters) {
    write_word(out,type.size());out.write(type.data(),type.size());
    write_word(out,parameters.size());
    for(auto value:parameters)write_word(out,value);
}
inline void header(input& in, std::string_view type,
                         std::initializer_list<std::uint64_t> parameters) {
    if(read_word(in)!=type.size())std::abort();
    std::array<char,64> bytes;
    for(std::size_t offset=0;offset<type.size();) {
        const auto count=std::min(bytes.size(),type.size()-offset);
        read_bytes(in,bytes.data(),count);
        if(std::memcmp(bytes.data(),type.data()+offset,count))std::abort();
        offset+=count;
    }
    if(read_word(in)!=parameters.size())std::abort();
    for(auto expected:parameters)
        if(read_word(in)!=expected)std::abort();
}

template<Serializable T> void serialize(output& out, const T& value) {
    T::serialize_header(out);value.serialize_raw(out);
}
template<Deserializable T> T deserialize(input& in) {
    T::serialize_header(in);return T::deserialize_raw(in);
}
// Context-dependent solver objects restore into their preallocated workspace.
template<class T>
concept Restorable = HeaderFor<T,input> && requires(T& value,input& in) {
    { value.deserialize_raw(in) } -> std::same_as<void>;
};
template<Restorable T> void deserialize_into(input& in,T& value) {
    T::serialize_header(in);value.deserialize_raw(in);
}
inline void expect_word(input& in,std::uint64_t expected) {
    if(read_word(in)!=expected)std::abort();
}
// Array headers describe type/encoding once. Field payloads use the field methods.
template<class T> void write_array(output& out,std::string_view role,std::span<const T> values) {
    header(out,role,{1});
    if constexpr(std::is_integral_v<T>)
        header(out,"IntegerArray",{1,sizeof(T),std::is_signed_v<T>,native_byte_order});
    else T::serialize_header(out);
    write_word(out,values.size());
    if constexpr(std::is_integral_v<T>)out.write(reinterpret_cast<const char*>(values.data()),values.size_bytes());
    else for(const auto& value:values)value.serialize_raw(out);
}
template<class T> void read_array(input& in,std::string_view role,std::span<T> values) {
    header(in,role,{1});
    if constexpr(std::is_integral_v<T>)
        header(in,"IntegerArray",{1,sizeof(T),std::is_signed_v<T>,native_byte_order});
    else T::serialize_header(in);
    expect_word(in,values.size());
    if constexpr(std::is_integral_v<T>)read_bytes(in,values.data(),values.size_bytes());
    else for(auto& value:values)value=T::deserialize_raw(in);
}
template<class K> void write_block(output& out,std::string_view role,std::span<const K> values,
                                   std::size_t rows,std::size_t columns) {
    if((columns && rows>values.size()/columns) || rows*columns!=values.size())std::abort();
    write_word(out,rows);write_word(out,columns);write_array<K>(out,role,values);
}
template<class K> void read_block(input& in,std::string_view role,std::span<K> values,
                                  std::size_t rows,std::size_t columns) {
    if((columns && rows>values.size()/columns) || rows*columns!=values.size())std::abort();
    expect_word(in,rows);expect_word(in,columns);read_array<K>(in,role,values);
}
} // namespace gc_io
