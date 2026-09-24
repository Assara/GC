#pragma once
#include "File.hpp"
#include <filesystem>

namespace gc_io {
inline std::string join(const std::string &parent, const std::string &child) {
    return parent.empty() ? child : parent + (parent.back() == '/' ? "" : "/") + child;
}
inline std::string parent_path(std::string path) {
    while (path.size() > 1 && path.back() == '/') path.pop_back();
    const auto pos = path.rfind('/');
    return pos == std::string::npos ? "" : pos == 0 ? "/" : path.substr(0, pos);
}
inline bool is_directory(const std::filesystem::path &path) {
    struct stat info{};
    return ::stat(path.c_str(), &info) == 0 && S_ISDIR(info.st_mode);
}
inline bool is_regular_file(const std::filesystem::path &path) {
    struct stat info{};
    return ::stat(path.c_str(), &info) == 0 && S_ISREG(info.st_mode);
}
inline bool create_directory(const std::filesystem::path &path) {
    if (!::mkdir(path.c_str(), 0700)) return true;
    if (errno == EEXIST && gc_io::is_directory(path)) return false;
    system_error("create directory " + path.string());
}
inline bool create_directories(const std::filesystem::path &path) {
    if (path.empty() || gc_io::is_directory(path)) return false;
    gc_io::create_directories(gc_io::parent_path(path.string()));
    return gc_io::create_directory(path);
}
inline bool exists(const std::filesystem::path &path) {
    std::error_code error;
    const bool result = std::filesystem::exists(path, error);
    if (error) fail("check path: " + error.message());
    return result;
}
inline void rename(const std::filesystem::path &from, const std::filesystem::path &to) {
    std::error_code error;
    std::filesystem::rename(from, to, error);
    if (error) fail("rename file: " + error.message());
}
inline void copy_file(const std::filesystem::path &from, const std::filesystem::path &to) {
    std::error_code error;
    std::filesystem::copy_file(from, to, error);
    if (error) fail("copy file: " + error.message());
}
// remove_all removes symlinks themselves; it does not traverse their targets.
inline void remove_all(const std::filesystem::path &path) {
    std::error_code error;
    std::filesystem::remove_all(path, error);
    if (error) fail("remove scratch path: " + error.message());
}
} // namespace gc_io
