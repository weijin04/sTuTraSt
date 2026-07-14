#ifndef TUTRAST_SHA256_H
#define TUTRAST_SHA256_H

#include <string>

std::string sha256_file(const std::string& path);
std::string sha256_text(const std::string& text);

#endif
