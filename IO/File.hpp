#pragma once
#include "Error.hpp"
#include <cerrno>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <string>
#include <string_view>
#include <memory>
#include <limits>
#include <algorithm>
#include <sys/stat.h>
#include <unistd.h>
#include <utility>

namespace gc_io {
inline const char *path_data(const char *path) { return path; }
template <class Path> const char *path_data(const Path &path) { return path.c_str(); }
[[noreturn]] inline void system_error(std::string_view operation) {
    fail(std::string(operation) + ": " + std::strerror(errno));
}

// Small reads share a lazy 64 KiB buffer. Large reads go directly into the
// destination. Input files must not be modified while a reader is using them.
class input {
    int fd_ = -1;
    mutable std::unique_ptr<char[]> data_, buffer_;
    static constexpr std::size_t buffer_capacity = 64 * 1024;
    mutable std::size_t buffer_offset_ = 0, buffer_size_ = 0;
    std::size_t size_ = 0, position_ = 0;
    bool failed_ = false, eof_ = false;
    void read_direct(void *destination, std::size_t count, std::size_t offset) const {
        auto *bytes = static_cast<char *>(destination);
        while (count) {
            const auto chunk = std::min(count,
                static_cast<std::size_t>(std::numeric_limits<ssize_t>::max()));
            const auto n = ::pread(fd_, bytes, chunk, static_cast<off_t>(offset));
            if (n < 0) {
                if (errno == EINTR) continue;
                system_error("read input");
            }
            if (!n) fail("input file truncated during read");
            bytes += n; offset += n; count -= n;
        }
    }
  public:
    template <class Path> explicit input(const Path &path) {
        fd_ = ::open(path_data(path), O_RDONLY);
        if (fd_ < 0) { failed_ = true; return; }
        struct stat info{};
        if (::fstat(fd_, &info)) system_error("stat input");
        if (info.st_size < 0 || static_cast<std::uintmax_t>(info.st_size) >
                                    std::numeric_limits<std::size_t>::max())
            fail("input file too large");
        size_ = static_cast<std::size_t>(info.st_size);
    }
    input(const input &) = delete;
    ~input() { if (fd_ >= 0) ::close(fd_); }
    explicit operator bool() const { return !failed_; }
    bool eof() const { return eof_; }
    bool bad() const { return fd_ < 0; }
    std::size_t size() const { return size_; }
    void read_at(void *destination, std::size_t count, std::size_t offset) const {
        if (fd_ < 0) fail("reading unopened input file");
        if (offset > size_ || count > size_ - offset) fail("input read out of range");
        if (count >= buffer_capacity) {
            read_direct(destination, count, offset);
            return;
        }
        auto *bytes = static_cast<char *>(destination);
        while (count) {
            if (offset < buffer_offset_ || offset - buffer_offset_ >= buffer_size_) {
                if (!buffer_) buffer_ = std::make_unique_for_overwrite<char[]>(buffer_capacity);
                buffer_offset_ = offset;
                buffer_size_ = std::min(buffer_capacity, size_ - offset);
                read_direct(buffer_.get(), buffer_size_, offset);
            }
            const auto available = std::min(count, buffer_size_ - (offset - buffer_offset_));
            std::memcpy(bytes, buffer_.get() + (offset - buffer_offset_), available);
            bytes += available; offset += available; count -= available;
        }
    }
    std::string_view contents() const {
        if (!size_) return {};
        if (!data_) {
            data_ = std::make_unique_for_overwrite<char[]>(size_);
            read_direct(data_.get(), size_, 0);
        }
        return {data_.get(), size_};
    }
    input &read(char *destination, std::size_t count) {
        if (failed_ || count > size_ - position_) {
            failed_ = true; eof_ = fd_ >= 0; return *this;
        }
        read_at(destination, count, position_);
        position_ += count;
        return *this;
    }
    int peek() {
        if (position_ == size_) { eof_ = true; return -1; }
        unsigned char byte;
        read_at(&byte, 1, position_);
        return byte;
    }
    bool line(std::string &result) {
        if (failed_ || position_ == size_) { eof_ = fd_ >= 0; return false; }
        const auto data = contents();
        const auto start = position_;
        while (position_ < size_ && data[position_] != '\n') ++position_;
        result.assign(data.data() + start, position_ - start);
        if (position_ < size_) ++position_;
        return true;
    }
};
inline bool getline(input &in, std::string &line) { return in.line(line); }

// Buffered byte output. Large writes bypass the small stdio buffer; no mapping
// growth or disk synchronization is needed for ordinary generated files.
class output {
    FILE *file_ = nullptr;
    bool failed_ = false;
    int fixed_precision_ = -1;

  public:
    output() = default;
    template <class Path> explicit output(const Path &path) { open(path); }
    output(const output &) = delete;
    output &operator=(const output &) = delete;
    output(output &&other) noexcept
        : file_(std::exchange(other.file_, nullptr)), failed_(other.failed_),
          fixed_precision_(other.fixed_precision_) {}
    ~output() { close(); }
    template <class Path> void open(const Path &path) {
        close();
        const int fd = ::open(path_data(path), O_WRONLY | O_CREAT | O_TRUNC, 0600);
        failed_ = fd < 0;
        if (failed_) return;
        file_ = ::fdopen(fd, "wb");
        if (!file_) {
            const int error = errno;
            ::close(fd);
            errno = error;
            system_error("open output");
        }
    }
    explicit operator bool() const { return !failed_; }
    void write(const char *bytes, std::size_t count) {
        if (!file_) fail("writing unopened output file");
        if (count && std::fwrite(bytes, 1, count, file_) != count)
            system_error("write output");
    }
    void put(char c) { write(&c, 1); }
    // Text adapters are defined separately in Text.hpp.
    void fixed_precision(int digits);
    int fixed_precision() const { return fixed_precision_; }
    template <class... T> void append(const T &...values);
    std::size_t tellp() const {
        if (!file_) fail("position of unopened output file");
        const auto offset = ::ftello(file_);
        if (offset < 0) system_error("output position");
        return static_cast<std::size_t>(offset);
    }
    void seekp(std::size_t offset) {
        if (!file_) fail("seeking unopened output file");
        flush();
        struct stat info{};
        if (::fstat(::fileno(file_), &info)) system_error("stat output");
        if (offset > static_cast<std::size_t>(info.st_size))
            fail("output seek out of range");
        if (::fseeko(file_, static_cast<off_t>(offset), SEEK_SET))
            system_error("seek output");
    }
    void flush() {
        if (file_ && std::fflush(file_)) system_error("flush output");
    }
    // Call explicitly when durable storage is required before publishing a file.
    void sync() {
        flush();
        if (file_ && ::fsync(::fileno(file_))) system_error("sync output");
    }
    void close() {
        if (file_ && std::fclose(std::exchange(file_, nullptr)))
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
