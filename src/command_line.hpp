#pragma once

#include <string>
#include <vector>

namespace CommandLine {

/// Returns the program arguments as UTF-8 strings.
///
/// std::filesystem and pancake treat narrow strings as UTF-8. On Windows argv
/// arrives in the ANSI code page (cp949 on a Korean PC), so a path such as
/// "C:\해석\case.txt" would not convert; there the arguments are taken from the
/// wide command line instead. Elsewhere argv is returned unchanged.
std::vector<std::string> utf8_arguments(int argc, char** argv);

}  // namespace CommandLine
