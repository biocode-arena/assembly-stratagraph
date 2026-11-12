#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

namespace sg {

inline double elapsed_sec(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

alignas(64) inline constexpr uint8_t BASE_TO_2BIT[256] = {
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,3,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,3,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4
};

inline constexpr char BIT2_TO_BASE[4] = {'A', 'C', 'G', 'T'};

inline uint8_t encode_base(char c) {
    return BASE_TO_2BIT[static_cast<uint8_t>(c)];
}

inline std::string revcomp_str(std::string_view s) {
    std::string out(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(s[s.size() - 1 - i])];
        out[i] = (b < 4) ? BIT2_TO_BASE[3 ^ b] : 'N';
    }
    return out;
}

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline uint64_t revcomp_word64_full(uint64_t v) {
    v = ~v;
    v = ((v & 0x3333333333333333ULL) << 2) | ((v >> 2) & 0x3333333333333333ULL);
    v = ((v & 0x0F0F0F0F0F0F0F0FULL) << 4) | ((v >> 4) & 0x0F0F0F0F0F0F0F0FULL);
    v = __builtin_bswap64(v);
    return v;
}

// Fixed-width 2-bit k-mer word for odd k <= 32*NW - 1 (NW = 1 -> k<=31, NW = 2 -> k<=63, NW = 4 -> k<=127)
// Base 0 is at bit 2*(k-1), Base k-1 is at bit 0 (w[0] bits 0..1).
template <size_t NW>
struct KmerWord {
    std::array<uint64_t, NW> w{};

    bool operator==(const KmerWord& o) const noexcept { return w == o.w; }
    bool operator!=(const KmerWord& o) const noexcept { return w != o.w; }
    bool operator<(const KmerWord& o) const noexcept {
        for (size_t i = NW; i-- > 0;) {
            if (w[i] != o.w[i]) return w[i] < o.w[i];
        }
        return false;
    }

    static inline void mask_high(std::array<uint64_t, NW>& arr, int k) noexcept {
        int total_bits = 2 * k;
        size_t top_w = static_cast<size_t>((total_bits - 1) >> 6);
        int rem = total_bits - static_cast<int>(top_w << 6);
        uint64_t m = (rem >= 64) ? ~0ULL : ((1ULL << rem) - 1ULL);
        arr[top_w] &= m;
        for (size_t i = top_w + 1; i < NW; ++i) arr[i] = 0ULL;
    }

    inline void shift_left_add(uint8_t b, int k) noexcept {
        if constexpr (NW == 1) {
            w[0] = ((w[0] << 2) | b) & ((1ULL << (2 * k)) - 1ULL);
        } else {
            for (size_t i = NW - 1; i > 0; --i) {
                w[i] = (w[i] << 2) | (w[i - 1] >> 62);
            }
            w[0] = (w[0] << 2) | b;
            mask_high(w, k);
        }
    }

    inline void shift_right_add(uint8_t b, int k) noexcept {
        if constexpr (NW == 1) {
            w[0] = (w[0] >> 2) | (uint64_t(b) << (2 * (k - 1)));
        } else {
            for (size_t i = 0; i + 1 < NW; ++i) {
                w[i] = (w[i] >> 2) | (w[i + 1] << 62);
            }
            w[NW - 1] >>= 2;
            int bit_pos = 2 * (k - 1);
            w[bit_pos >> 6] |= (uint64_t(b) << (bit_pos & 63));
            mask_high(w, k);
        }
    }

    inline uint8_t get_base(int pos, int k) const noexcept {
        int bit_pos = 2 * (k - 1 - pos);
        return static_cast<uint8_t>((w[bit_pos >> 6] >> (bit_pos & 63)) & 3ULL);
    }

    inline KmerWord revcomp(int k) const noexcept {
        if constexpr (NW == 1) {
            KmerWord r;
            r.w[0] = revcomp_word64_full(w[0]) >> (64 - 2 * k);
            return r;
        } else {
            std::array<uint64_t, NW> tmp;
            for (size_t i = 0; i < NW; ++i) {
                tmp[NW - 1 - i] = revcomp_word64_full(w[i]);
            }
            int shift = int(NW) * 64 - 2 * k;
            int word_shift = shift >> 6;
            int bit_shift = shift & 63;
            KmerWord r{};
            for (size_t i = 0; i + word_shift < NW; ++i) {
                uint64_t v = tmp[i + word_shift] >> bit_shift;
                if (bit_shift > 0 && (i + word_shift + 1) < NW) {
                    v |= tmp[i + word_shift + 1] << (64 - bit_shift);
                }
                r.w[i] = v;
            }
            mask_high(r.w, k);
            return r;
        }
    }

    inline uint64_t hash() const noexcept {
        if constexpr (NW == 1) {
            return splitmix64(w[0]);
        } else if constexpr (NW == 2) {
            return splitmix64(w[0] ^ splitmix64(w[1] + 0x517cc1b727220a95ULL));
        } else {
            uint64_t h = splitmix64(w[0]);
            for (size_t i = 1; i < NW; ++i) {
                h = splitmix64(h ^ (w[i] + 0x9e3779b97f4a7c15ULL * i));
            }
            return h;
        }
    }

    inline std::string to_string(int k) const {
        std::string s(k, 'A');
        for (int i = 0; i < k; ++i) s[i] = BIT2_TO_BASE[get_base(i, k)];
        return s;
    }

    static inline KmerWord from_string(std::string_view sv) {
        KmerWord x{};
        int k = static_cast<int>(sv.size());
        for (int i = 0; i < k; ++i) {
            x.shift_left_add(encode_base(sv[i]) & 3, k);
        }
        return x;
    }
};

struct PackedReadStore {
    std::vector<uint64_t> seq_words;
    std::vector<uint64_t> hq_words;
    std::vector<uint64_t> bit_starts;
    std::vector<uint32_t> lengths;
    bool store_hq = false;

    void clear() {
        seq_words.clear();
        hq_words.clear();
        bit_starts.clear();
        lengths.clear();
    }

    void init(bool with_hq, size_t reserve_reads = 0, size_t reserve_bases = 0) {
        clear();
        store_hq = with_hq;
        bit_starts.reserve(reserve_reads + 1);
        lengths.reserve(reserve_reads);
        bit_starts.push_back(0);
        seq_words.reserve((reserve_bases + 31) / 32 + 4);
        if (with_hq) hq_words.reserve((reserve_bases + 63) / 64 + 4);
    }

    size_t size() const noexcept { return lengths.size(); }
    uint64_t total_bases() const noexcept { return bit_starts.empty() ? 0 : bit_starts.back(); }

    void append_read(const uint8_t* bases2bit, const uint8_t* hq_flags, uint32_t len) {
        uint64_t start_base = bit_starts.back();
        uint64_t end_base = start_base + len;
        size_t req_seq_words = (end_base * 2 + 63) / 64;
        if (seq_words.size() < req_seq_words) seq_words.resize(req_seq_words, 0ULL);
        for (uint32_t i = 0; i < len; ++i) {
            uint64_t bp = start_base + i;
            seq_words[bp >> 5] |= (uint64_t(bases2bit[i] & 3U) << ((bp & 31U) << 1));
        }
        if (store_hq && hq_flags) {
            size_t req_hq_words = (end_base + 63) / 64;
            if (hq_words.size() < req_hq_words) hq_words.resize(req_hq_words, 0ULL);
            for (uint32_t i = 0; i < len; ++i) {
                if (hq_flags[i]) {
                    uint64_t bp = start_base + i;
                    hq_words[bp >> 6] |= (1ULL << (bp & 63U));
                }
            }
        }
        lengths.push_back(len);
        bit_starts.push_back(end_base);
    }

    inline uint8_t get_base(size_t read_id, uint32_t pos) const noexcept {
        uint64_t bp = bit_starts[read_id] + pos;
        return static_cast<uint8_t>((seq_words[bp >> 5] >> ((bp & 31U) << 1)) & 3ULL);
    }

    inline bool is_hq(size_t read_id, uint32_t pos) const noexcept {
        if (!store_hq) return true;
        uint64_t bp = bit_starts[read_id] + pos;
        return ((hq_words[bp >> 6] >> (bp & 63U)) & 1ULL) != 0;
    }

    inline void unpack_read(size_t read_id, std::string& out) const {
        uint32_t len = lengths[read_id];
        out.resize(len);
        uint64_t bp = bit_starts[read_id];
        for (uint32_t i = 0; i < len; ++i, ++bp) {
            out[i] = BIT2_TO_BASE[(seq_words[bp >> 5] >> ((bp & 31U) << 1)) & 3ULL];
        }
    }

    inline void unpack_slice(size_t read_id, uint32_t start, uint32_t len, bool rev, std::string& out) const {
        out.resize(len);
        if (!rev) {
            uint64_t bp = bit_starts[read_id] + start;
            for (uint32_t i = 0; i < len; ++i, ++bp) {
                out[i] = BIT2_TO_BASE[(seq_words[bp >> 5] >> ((bp & 31U) << 1)) & 3ULL];
            }
        } else {
            uint64_t bp = bit_starts[read_id] + start + len - 1;
            for (uint32_t i = 0; i < len; ++i, --bp) {
                uint8_t b = (seq_words[bp >> 5] >> ((bp & 31U) << 1)) & 3ULL;
                out[i] = BIT2_TO_BASE[3 ^ b];
            }
        }
    }
};

struct Contig {
    std::string seq;
    double cov = 1.0;
    bool circular = false;
};

inline void write_contigs_fasta(const std::filesystem::path& out_path, std::vector<Contig>& contigs, size_t min_len = 500) {
    std::vector<size_t> order;
    order.reserve(contigs.size());
    for (size_t i = 0; i < contigs.size(); ++i) {
        if (contigs[i].seq.size() >= min_len) order.push_back(i);
    }
    if (order.empty() && !contigs.empty()) {
        for (size_t i = 0; i < contigs.size(); ++i) {
            if (!contigs[i].seq.empty()) order.push_back(i);
        }
    }
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        if (contigs[a].seq.size() != contigs[b].seq.size())
            return contigs[a].seq.size() > contigs[b].seq.size();
        return contigs[a].seq < contigs[b].seq;
    });

    std::ofstream out(out_path, std::ios::binary);
    std::string buf;
    buf.reserve(1 << 20);
    size_t idx = 1;
    for (size_t i : order) {
        const auto& c = contigs[i];
        buf += ">contig_";
        buf += std::to_string(idx++);
        buf += " len=";
        buf += std::to_string(c.seq.size());
        buf += " cov=";
        char cov_buf[32];
        std::snprintf(cov_buf, sizeof(cov_buf), "%.1f", c.cov);
        buf += cov_buf;
        if (c.circular) buf += " circular=true";
        buf += '\n';
        buf += c.seq;
        buf += '\n';
        if (buf.size() >= (1 << 20)) {
            out.write(buf.data(), static_cast<std::streamsize>(buf.size()));
            buf.clear();
        }
    }
    if (!buf.empty()) {
        out.write(buf.data(), static_cast<std::streamsize>(buf.size()));
    }
    out.flush();
}

} // namespace sg
