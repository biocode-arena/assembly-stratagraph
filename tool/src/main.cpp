#include "common.hpp"
#include "lr_assembler.hpp"
#include "sr_assembler.hpp"

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

std::string trim_ws(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) a++;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) b--;
    return s.substr(a, b - a);
}

std::vector<std::string> split_char(const std::string& s, char delim) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, delim)) {
        std::string t = trim_ws(item);
        if (!t.empty()) out.push_back(t);
    }
    return out;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: stratagraph <manifest.tsv> <out.fa> <threads> [workdir]\n";
        return 1;
    }

    fs::path manifest_path = argv[1];
    fs::path out_fa = argv[2];
    int threads = std::max(1, std::stoi(argv[3]));
    fs::path manifest_dir = manifest_path.parent_path();
    if (manifest_dir.empty()) manifest_dir = ".";

    std::ifstream in(manifest_path);
    if (!in) {
        std::cerr << "Error: cannot open manifest " << manifest_path << "\n";
        return 1;
    }

    std::vector<std::pair<fs::path, fs::path>> sr_pairs;
    std::vector<fs::path> sr_singles;
    std::vector<fs::path> lr_files;
    std::string lr_tech = "ont";

    std::string line;
    bool first_nonempty = true;
    int col_tech = 1, col_files = 2;

    while (std::getline(in, line)) {
        line = trim_ws(line);
        if (line.empty() || line[0] == '#') continue;
        auto cols = split_char(line, '\t');
        if (cols.size() < 3) continue;

        if (first_nonempty) {
            first_nonempty = false;
            std::string h0 = cols[0], h1 = cols[1];
            std::transform(h0.begin(), h0.end(), h0.begin(), [](unsigned char c) { return std::tolower(c); });
            std::transform(h1.begin(), h1.end(), h1.begin(), [](unsigned char c) { return std::tolower(c); });
            if (h0 == "sample" || h1 == "tech") {
                for (int i = 0; i < (int)cols.size(); ++i) {
                    std::string h = cols[i];
                    std::transform(h.begin(), h.end(), h.begin(), [](unsigned char c) { return std::tolower(c); });
                    if (h == "tech") col_tech = i;
                    else if (h == "files") col_files = i;
                }
                continue;
            }
        }

        if (col_tech >= (int)cols.size() || col_files >= (int)cols.size()) continue;
        std::string tech = cols[col_tech];
        std::transform(tech.begin(), tech.end(), tech.begin(), [](unsigned char c) { return std::tolower(c); });
        auto raw_paths = split_char(cols[col_files], ',');
        std::vector<fs::path> resolved;
        for (const auto& rp : raw_paths) {
            fs::path p(rp);
            resolved.push_back(p.is_absolute() ? p : (manifest_dir / p));
        }

        if (tech == "illumina" || tech == "short" || tech == "sr") {
            if (resolved.size() >= 2) {
                for (size_t i = 0; i + 1 < resolved.size(); i += 2) {
                    sr_pairs.push_back({resolved[i], resolved[i + 1]});
                }
                if (resolved.size() % 2 == 1) sr_singles.push_back(resolved.back());
            } else if (resolved.size() == 1) {
                sr_singles.push_back(resolved[0]);
            }
        } else {
            if (tech == "hifi" || tech == "pacbio") lr_tech = "hifi";
            else lr_tech = "ont";
            for (auto& p : resolved) lr_files.push_back(std::move(p));
        }
    }

    std::vector<sg::Contig> contigs;
    if (!lr_files.empty() && sr_pairs.empty() && sr_singles.empty()) {
        contigs = sg::assemble_long_reads(lr_files, lr_tech, threads);
    } else if (!sr_pairs.empty() || !sr_singles.empty()) {
        contigs = sg::assemble_short_reads(sr_pairs, sr_singles, threads);
    } else {
        std::cerr << "Error: no valid input files found in manifest " << manifest_path << "\n";
        return 1;
    }

    sg::write_contigs_fasta(out_fa, contigs, 500);
    return 0;
}
