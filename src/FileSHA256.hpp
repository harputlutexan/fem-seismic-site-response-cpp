#ifndef FILE_SHA256_HPP
#define FILE_SHA256_HPP
#include <string>

// SHA-256 of exact source-file bytes; independent of any CSV numeric parsing.
std::string sha256File(const std::string& path);
#endif