#pragma once

#include "common.hpp"
#include <filesystem>
#include <string>
#include <vector>

namespace sg {

std::vector<Contig> assemble_long_reads(
    const std::vector<std::filesystem::path>& files,
    const std::string& tech,
    int threads);

} // namespace sg
