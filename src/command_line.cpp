#include "command_line.hpp"

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <shellapi.h>
#endif

namespace CommandLine {

std::vector<std::string> utf8_arguments(int argc, char** argv) {
    std::vector<std::string> arguments(argv, argv + argc);
#ifdef _WIN32
    int wide_count = 0;
    LPWSTR* wide = CommandLineToArgvW(GetCommandLineW(), &wide_count);
    if (wide == nullptr) return arguments;
    // Use the wide arguments only when they line up with argv (they always do
    // for a normal start; mpiexec passes the same command line to every rank).
    if (wide_count == argc) {
        for (int i = 0; i < wide_count; ++i) {
            const int bytes = WideCharToMultiByte(CP_UTF8, 0, wide[i], -1, nullptr, 0, nullptr, nullptr);
            if (bytes <= 0) continue;
            std::string utf8(static_cast<std::size_t>(bytes), '\0');
            WideCharToMultiByte(CP_UTF8, 0, wide[i], -1, utf8.data(), bytes, nullptr, nullptr);
            utf8.resize(static_cast<std::size_t>(bytes) - 1);  // drop the terminating NUL
            arguments[static_cast<std::size_t>(i)] = std::move(utf8);
        }
    }
    LocalFree(wide);
#endif
    return arguments;
}

}  // namespace CommandLine
