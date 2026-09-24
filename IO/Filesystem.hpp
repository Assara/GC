#pragma once
#include "Error.hpp"
#include <filesystem>

// Non-generation callers retain filesystem paths, but always use error-code
// overloads for I/O. Graph generation uses IO/Directory.hpp instead.
namespace gc_io::filesystem {
inline bool create_directory(const std::filesystem::path &path) {
    std::error_code error;
    const bool result = std::filesystem::create_directory(path, error);
    if (error)
        fail("create directory: " + error.message());
    return result;
}
inline bool create_directories(const std::filesystem::path &path) {
    std::error_code error;
    const bool result = std::filesystem::create_directories(path, error);
    if (error)
        fail("create directories: " + error.message());
    return result;
}
inline bool exists(const std::filesystem::path &path) {
    std::error_code error;
    const bool result = std::filesystem::exists(path, error);
    if (error)
        fail("check path: " + error.message());
    return result;
}
inline void rename(const std::filesystem::path &from, const std::filesystem::path &to) {
    std::error_code error;
    std::filesystem::rename(from, to, error);
    if (error)
        fail("rename file: " + error.message());
}
inline void copy_file(const std::filesystem::path &from, const std::filesystem::path &to) {
    std::error_code error;
    std::filesystem::copy_file(from, to, error);
    if (error)
        fail("copy file: " + error.message());
}
} // namespace gc_io::filesystem
