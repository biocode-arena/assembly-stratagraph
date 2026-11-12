#pragma once

#include "common.hpp"
#include <filesystem>
#include <utility>
#include <vector>

namespace sg {

std::vector<Contig> assemble_short_reads(
    const std::vector<std::pair<std::filesystem::path, std::filesystem::path>>& paired_files,
    const std::vector<std::filesystem::path>& single_files,
    int threads);

} // namespace sg
