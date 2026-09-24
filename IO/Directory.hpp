#pragma once
#include "File.hpp"
#include <cerrno>
#include <dirent.h>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>
namespace gc_io {
inline std::string join(const std::string &parent, const std::string &child) {
    return parent.empty() ? child : parent + (parent.back() == '/' ? "" : "/") + child;
}
inline std::string parent_path(std::string path) {
    while (path.size() > 1 && path.back() == '/')
        path.pop_back();
    auto pos = path.rfind('/');
    return pos == std::string::npos ? "" : pos == 0 ? "/" : path.substr(0, pos);
}
inline bool is_directory(const std::string &path) {
    struct stat s{};
    return ::stat(path.c_str(), &s) == 0 && S_ISDIR(s.st_mode);
}
inline bool is_regular_file(const std::string &path) {
    struct stat s{};
    return ::stat(path.c_str(), &s) == 0 && S_ISREG(s.st_mode);
}
inline bool create_directory(const std::string &path) {
    if (!::mkdir(path.c_str(), 0700))
        return true;
    if (errno == EEXIST && is_directory(path))
        return false;
    system_error("create directory " + path);
    return false;
}
inline void create_directories(const std::string &path) {
    if (path.empty() || is_directory(path))
        return;
    create_directories(parent_path(path));
    create_directory(path);
}
// Scratch directories are owned by the current run. Do not follow symlinks.
inline void remove_all(const std::string &path) {
    struct stat s{};
    if (::lstat(path.c_str(), &s)) {
        if (errno == ENOENT)
            return;
        system_error("stat scratch path");
    }
    if (!S_ISDIR(s.st_mode)) {
        if (::unlink(path.c_str()))
            system_error("remove scratch file");
        return;
    }
    DIR *directory = ::opendir(path.c_str());
    if (!directory)
        system_error("open scratch directory");
    for (;;) {
        errno = 0;
        auto *entry = ::readdir(directory);
        if (!entry) {
            if (errno)
                system_error("read scratch directory");
            break;
        }
        std::string name(entry->d_name);
        if (name == "." || name == "..")
            continue;
        remove_all(join(path, name));
    }
    if (::closedir(directory) || ::rmdir(path.c_str()))
        system_error("remove scratch directory");
}
} // namespace gc_io
