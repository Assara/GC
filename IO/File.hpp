#pragma once
#include "Error.hpp"
#include <algorithm>
#include <cerrno>
#include <charconv>
#include <cstring>
#include <fcntl.h>
#include <limits>
#include <string>
#include <string_view>
#include <sys/mman.h>
#include <sys/stat.h>
#include <type_traits>
#include <unistd.h>
#include <utility>
#include <vector>

namespace gc_io {
inline const char *path_data(const char *path) { return path; }
template <class Path> const char *path_data(const Path &path) { return path.c_str(); }
[[noreturn]] inline void system_error(std::string_view operation) {
    fail(std::string(operation) + ": " + std::strerror(errno));
}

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

// Read-only mapping with a checked cursor. Empty files are valid inputs.
class input {
    int fd_ = -1;
    const char *data_ = nullptr;
    std::size_t size_ = 0, position_ = 0;
    bool failed_ = false, eof_ = false;

  public:
    template <class Path> explicit input(const Path &path) {
        fd_ = ::open(path_data(path), O_RDONLY);
        if (fd_ < 0) {
            failed_ = true;
            return;
        }
        struct stat info{};
        if (::fstat(fd_, &info) || info.st_size < 0)
            system_error("stat input");
        size_ = static_cast<std::size_t>(info.st_size);
        if (size_) {
            auto *p = ::mmap(nullptr, size_, PROT_READ, MAP_PRIVATE, fd_, 0);
            if (p == MAP_FAILED)
                system_error("map input");
            data_ = static_cast<const char *>(p);
        }
    }
    input(const input &) = delete;
    ~input() {
        if (data_)
            ::munmap(const_cast<char *>(data_), size_);
        if (fd_ >= 0)
            ::close(fd_);
    }
    explicit operator bool() const { return !failed_; }
    bool eof() const { return eof_; }
    bool bad() const { return fd_ < 0; }
    std::size_t size() const { return size_; }
    std::string_view contents() const {
        return size_ ? std::string_view(data_, size_) : std::string_view{};
    }
    input &read(char *destination, std::size_t count) {
        if (failed_ || count > size_ - position_) {
            failed_ = true;
            eof_ = fd_ >= 0;
            return *this;
        }
        if (count)
            std::memcpy(destination, data_ + position_, count);
        position_ += count;
        return *this;
    }
    int peek() {
        if (position_ == size_) {
            eof_ = true;
            return -1;
        }
        return static_cast<unsigned char>(data_[position_]);
    }
    bool line(std::string &result) {
        if (failed_ || position_ == size_) {
            eof_ = fd_ >= 0;
            return false;
        }
        auto start = position_;
        while (position_ < size_ && data_[position_] != '\n')
            ++position_;
        result.assign(data_ + start, position_ - start);
        if (position_ < size_)
            ++position_;
        return true;
    }
};
inline bool getline(input &in, std::string &line) { return in.line(line); }

// A growing MAP_SHARED file. Capacity is disk-backed, not a second RAM buffer.
// close/flush remove unused capacity so the external byte encoding is unchanged.
class output {
    int fd_ = -1;
    char *data_ = nullptr;
    std::size_t capacity_ = 0, position_ = 0, size_ = 0;
    bool failed_ = false;
    int fixed_precision_ = -1;
    void reserve(std::size_t needed) {
        if (needed <= capacity_)
            return;
        if (needed > std::size_t(std::numeric_limits<off_t>::max()))
            fail("output file too large");
        std::size_t next = std::max(
            needed, capacity_ && capacity_ <= std::size_t(std::numeric_limits<off_t>::max()) / 2
                        ? capacity_ * 2
                        : std::size_t(65536));
        if (data_ && ::munmap(data_, capacity_))
            system_error("unmap output");
        data_ = nullptr;
        capacity_ = 0;
        if (::ftruncate(fd_, next))
            system_error("size output");
        const int error = ::posix_fallocate(fd_, 0, next);
        if (error && error != EOPNOTSUPP && error != ENOSYS && error != EINVAL) {
            errno = error;
            system_error("reserve output disk space");
        }
        auto *p = ::mmap(nullptr, next, PROT_READ | PROT_WRITE, MAP_SHARED, fd_, 0);
        if (p == MAP_FAILED)
            system_error("map output");
        data_ = static_cast<char *>(p);
        capacity_ = next;
    }

  public:
    output() = default;
    template <class Path> explicit output(const Path &path) { open(path); }
    output(const output &) = delete;
    output &operator=(const output &) = delete;
    output(output &&other) noexcept
        : fd_(std::exchange(other.fd_, -1)), data_(std::exchange(other.data_, nullptr)),
          capacity_(std::exchange(other.capacity_, 0)), position_(other.position_),
          size_(other.size_), failed_(other.failed_), fixed_precision_(other.fixed_precision_) {}
    ~output() { close(); }
    template <class Path> void open(const Path &path) {
        close();
        position_ = size_ = 0;
        fd_ = ::open(path_data(path), O_RDWR | O_CREAT | O_TRUNC, 0600);
        failed_ = fd_ < 0;
    }
    explicit operator bool() const { return !failed_; }
    void write(const char *bytes, std::size_t count) {
        if (fd_ < 0)
            fail("writing unopened output file");
        if (count > std::numeric_limits<std::size_t>::max() - position_)
            fail("output size overflow");
        if (!count)
            return;
        reserve(position_ + count);
        std::memcpy(data_ + position_, bytes, count);
        position_ += count;
        size_ = std::max(size_, position_);
    }
    void put(char c) { write(&c, 1); }
    void fixed_precision(int digits) {
        if (digits < 0 || digits > 18)
            fail("invalid decimal precision");
        fixed_precision_ = digits;
    }
    int fixed_precision() const { return fixed_precision_; }
    template <class... T> void append(const T &...values) { (append_one(*this, values), ...); }
    std::size_t tellp() const { return position_; }
    void seekp(std::size_t offset) {
        if (offset > size_)
            fail("output seek out of range");
        position_ = offset;
    }
    void flush() {
        if (fd_ < 0)
            return;
        if (data_) {
            if (::msync(data_, capacity_, MS_SYNC))
                system_error("flush output");
            if (::munmap(data_, capacity_))
                system_error("unmap output");
            data_ = nullptr;
            capacity_ = 0;
        }
        if (::ftruncate(fd_, size_) || ::fsync(fd_))
            system_error("flush output file");
    }
    void close() {
        if (fd_ < 0)
            return;
        flush();
        const int fd = std::exchange(fd_, -1);
        if (::close(fd))
            system_error("close output");
    }
};

// Kernel pseudo-files report zero length and cannot be mmap'ed.
inline bool read_text(const std::string &path, std::string &text) {
    int fd = ::open(path.c_str(), O_RDONLY);
    if (fd < 0)
        return false;
    text.clear();
    char buffer[4096];
    bool ok = true;
    for (;;) {
        auto n = ::read(fd, buffer, sizeof(buffer));
        if (n < 0) {
            if (errno == EINTR)
                continue;
            ok = false;
            break;
        }
        if (!n)
            break;
        text.append(buffer, n);
    }
    if (::close(fd))
        ok = false;
    return ok;
}
} // namespace gc_io
