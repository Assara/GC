#pragma once
#include "File.hpp"
#include <charconv>
#include <type_traits>

namespace gc_io {
// Parsing is explicit and never uses the exception-throwing stoi/stoul family.
template <class T> bool parse(std::string_view text, T &value) {
    while (!text.empty() && (text.front() == ' ' || text.front() == '\t' || text.front() == '\n' ||
                             text.front() == '\r'))
        text.remove_prefix(1);
    if (!text.empty() && text.front() == '+')
        text.remove_prefix(1);
    if (text.empty())
        return false;
    const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
    return error == std::errc{} && end == text.data() + text.size();
}
template <class T> T number(std::string_view text, std::size_t *consumed = nullptr) {
    const auto original = text.size();
    while (!text.empty() && (text.front() == ' ' || text.front() == '\t'))
        text.remove_prefix(1);
    if (!text.empty() && text.front() == '+')
        text.remove_prefix(1);
    if (text.empty())
        fail("empty numeric input");
    T value{};
    const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
    if (error != std::errc{} || (!consumed && end != text.data() + text.size()))
        fail("invalid numeric input: " + std::string(text));
    if (consumed)
        *consumed = original - text.size() + std::size_t(end - text.data());
    return value;
}
class tokens {
    std::string_view remaining_;

  public:
    explicit tokens(std::string_view text) : remaining_(text) {}
    std::string_view next() {
        const auto start = remaining_.find_first_not_of(" \t\r\n");
        if (start == std::string_view::npos) {
            remaining_ = {};
            return {};
        }
        remaining_.remove_prefix(start);
        const auto end = remaining_.find_first_of(" \t\r\n");
        auto result = remaining_.substr(0, end);
        remaining_.remove_prefix(result.size());
        return result;
    }
    template <class... T> bool read(T &...value) { return (parse(next(), value) && ...); }
};

template <class Field> bool parse_field(std::string_view text, Field &value) {
    if constexpr (requires { Field::parse_text(text, value); })
        return Field::parse_text(text, value);
    else {
        long long number = 0;
        if (!parse(text, number))
            return false;
        value = Field{number};
        return true;
    }
}

// Plain text formatting shared by small metadata and mapped file output.
template <class Destination, class T> void append_one(Destination &out, const T &value) {
    if constexpr (std::is_same_v<T, char>)
        out.write(&value, 1);
    else if constexpr (std::is_convertible_v<T, std::string_view>) {
        std::string_view text(value);
        out.write(text.data(), text.size());
    } else if constexpr (std::is_same_v<T, bool>) {
        const char c = value ? '1' : '0';
        out.write(&c, 1);
    } else if constexpr (std::is_arithmetic_v<T>) {
        char buffer[128];
        auto result = [&] {
            if constexpr (std::is_floating_point_v<T>) {
                int precision = -1;
                if constexpr (requires { out.fixed_precision(); })
                    precision = out.fixed_precision();
                return std::to_chars(buffer, buffer + sizeof(buffer), value,
                                     precision < 0 ? std::chars_format::general
                                                   : std::chars_format::fixed,
                                     precision < 0 ? 6 : precision);
            } else
                return std::to_chars(buffer, buffer + sizeof(buffer), value);
        }();
        if (result.ec != std::errc{})
            fail("numeric formatting failed");
        out.write(buffer, result.ptr - buffer);
    } else if constexpr (requires {
                             value.numerator();
                             value.denominator();
                         }) {
        append_one(out, value.numerator().template convert_to<std::string>());
        if (value.denominator() != 1) {
            append_one(out, '/');
            append_one(out, value.denominator().template convert_to<std::string>());
        }
    } else if constexpr (requires { value.value(); })
        append_one(out, value.value());
    else
        static_assert(sizeof(T) == 0, "unsupported text output type");
}
class text {
    std::string data_;

  public:
    void write(const char *data, std::size_t size) { data_.append(data, size); }
    template <class... T> void append(const T &...value) { (append_one(*this, value), ...); }
    const std::string &str() const { return data_; }
};

inline void output::fixed_precision(int digits) {
    if (digits < 0 || digits > 18) fail("invalid decimal precision");
    fixed_precision_ = digits;
}
template <class... T> void output::append(const T &...values) {
    (append_one(*this, values), ...);
}
} // namespace gc_io
