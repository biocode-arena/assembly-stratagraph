#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

namespace sg {

// Zero-dependency RFC 1952 (Gzip) + RFC 1951 (Deflate) + Plain file streaming reader.
// Supports multi-member concatenated .gz / BGZF streams and plain uncompressed files.
class ByteStreamReader {
public:
    explicit ByteStreamReader(const std::filesystem::path& path) {
        fp_ = std::fopen(path.c_str(), "rb");
        if (!fp_) {
            throw std::runtime_error("Cannot open input file: " + path.string());
        }
        in_buf_.resize(IN_BUF_SIZE);
        win_.resize(WIN_SIZE, 0);
        refill_in();
        if (in_end_ - in_pos_ >= 2 && in_buf_[0] == 0x1f && in_buf_[1] == 0x8b) {
            is_gzip_ = true;
            if (!start_gzip_member()) {
                eof_ = true;
            }
        }
    }

    ~ByteStreamReader() {
        if (fp_) std::fclose(fp_);
    }

    ByteStreamReader(const ByteStreamReader&) = delete;
    ByteStreamReader& operator=(const ByteStreamReader&) = delete;

    // Reads a line (excluding '\r' and '\n') into out. Returns false at EOF if nothing read.
    bool read_line(std::string& out) {
        out.clear();
        if (eof_ && out_pos_ >= out_end_) return false;
        bool got_any = false;
        while (true) {
            if (out_pos_ >= out_end_) {
                if (!produce_chunk()) {
                    if (!out.empty() && out.back() == '\r') out.pop_back();
                    return got_any;
                }
            }
            got_any = true;
            const uint8_t* start = out_ptr_ + out_pos_;
            size_t avail = out_end_ - out_pos_;
            const void* nl = std::memchr(start, '\n', avail);
            if (nl) {
                size_t len = static_cast<const uint8_t*>(nl) - start;
                out.append(reinterpret_cast<const char*>(start), len);
                out_pos_ += len + 1;
                if (!out.empty() && out.back() == '\r') out.pop_back();
                return true;
            } else {
                out.append(reinterpret_cast<const char*>(start), avail);
                out_pos_ = out_end_;
            }
        }
    }

private:
    static constexpr size_t IN_BUF_SIZE = 1 << 20; // 1 MiB compressed buffer
    static constexpr size_t WIN_SIZE = 1 << 16;    // 64 KiB output/sliding window (>= 32 KiB LZ77 distance)
    static constexpr size_t WIN_MASK = WIN_SIZE - 1;

    struct HuffTable {
        // Fast 9-bit primary lookup + overflow linear/tree table; max Deflate code len = 15.
        // Entry: bits 0..10 = symbol, bits 11..15 = bit_length (0 = needs slow decode or invalid)
        std::array<uint16_t, 512> fast{};
        std::array<uint16_t, 16> counts{};
        std::array<uint16_t, 16> first_code{};
        std::array<uint16_t, 16> first_idx{};
        std::array<uint16_t, 320> syms{};
        int max_bits = 0;

        void build(const uint8_t* lengths, int nsyms) {
            fast.fill(0);
            counts.fill(0);
            max_bits = 0;
            for (int i = 0; i < nsyms; ++i) {
                int l = lengths[i];
                if (l > 0) {
                    counts[l]++;
                    if (l > max_bits) max_bits = l;
                }
            }
            uint16_t code = 0;
            uint16_t idx = 0;
            for (int bits = 1; bits <= 15; ++bits) {
                code = static_cast<uint16_t>((code + counts[bits - 1]) << 1);
                first_code[bits] = code;
                first_idx[bits] = idx;
                idx = static_cast<uint16_t>(idx + counts[bits]);
            }
            std::array<uint16_t, 16> next_idx = first_idx;
            std::array<uint16_t, 16> next_code = first_code;
            for (int sym = 0; sym < nsyms; ++sym) {
                int l = lengths[sym];
                if (l == 0) continue;
                syms[next_idx[l]++] = static_cast<uint16_t>(sym);
                uint16_t c = next_code[l]++;
                if (l <= 9) {
                    // Reverse bits for LSB-first Deflate bit stream
                    uint16_t rev = 0;
                    for (int b = 0; b < l; ++b) {
                        rev = static_cast<uint16_t>((rev << 1) | ((c >> b) & 1));
                    }
                    uint16_t entry = static_cast<uint16_t>(sym | (l << 11));
                    uint16_t step = static_cast<uint16_t>(1U << l);
                    for (uint16_t fill = rev; fill < 512; fill = static_cast<uint16_t>(fill + step)) {
                        fast[fill] = entry;
                    }
                }
            }
        }
    };

    std::FILE* fp_ = nullptr;
    std::vector<uint8_t> in_buf_;
    size_t in_pos_ = 0;
    size_t in_end_ = 0;
    bool file_eof_ = false;
    bool eof_ = false;
    bool is_gzip_ = false;

    uint64_t bit_buf_ = 0;
    int bit_cnt_ = 0;

    std::vector<uint8_t> win_;
    size_t win_pos_ = 0;      // current write cursor in win_ [0 .. WIN_SIZE)
    size_t flushed_pos_ = 0;  // start of unread bytes in win_

    const uint8_t* out_ptr_ = nullptr;
    size_t out_pos_ = 0;
    size_t out_end_ = 0;

    // Deflate state machine across chunks
    bool in_member_ = false;
    bool final_block_ = false;
    int block_mode_ = 0; // 0 = need new block header, 1 = stored block, 2 = huffman block
    size_t stored_rem_ = 0;
    size_t pending_copy_len_ = 0;
    size_t pending_copy_dist_ = 0;
    HuffTable litlen_tab_;
    HuffTable dist_tab_;

    void refill_in() {
        if (file_eof_) return;
        if (in_pos_ > 0) {
            size_t rem = in_end_ - in_pos_;
            if (rem > 0) std::memmove(in_buf_.data(), in_buf_.data() + in_pos_, rem);
            in_pos_ = 0;
            in_end_ = rem;
        }
        if (in_end_ < IN_BUF_SIZE) {
            size_t n = std::fread(in_buf_.data() + in_end_, 1, IN_BUF_SIZE - in_end_, fp_);
            in_end_ += n;
            if (n == 0) file_eof_ = true;
        }
    }

    inline bool ensure_bits(int n) {
        while (bit_cnt_ < n) {
            if (in_pos_ >= in_end_) {
                refill_in();
                if (in_pos_ >= in_end_) return false;
            }
            bit_buf_ |= static_cast<uint64_t>(in_buf_[in_pos_++]) << bit_cnt_;
            bit_cnt_ += 8;
        }
        return true;
    }

    inline uint32_t peek_bits(int n) const noexcept {
        return static_cast<uint32_t>(bit_buf_ & ((1ULL << n) - 1ULL));
    }

    inline void drop_bits(int n) noexcept {
        bit_buf_ >>= n;
        bit_cnt_ -= n;
    }

    inline uint32_t get_bits(int n) {
        ensure_bits(n);
        uint32_t v = peek_bits(n);
        drop_bits(n);
        return v;
    }

    inline void align_byte() noexcept {
        int skip = bit_cnt_ & 7;
        if (skip > 0) drop_bits(skip);
    }

    bool read_raw_byte(uint8_t& b) {
        if (bit_cnt_ >= 8) {
            b = static_cast<uint8_t>(bit_buf_ & 0xFF);
            drop_bits(8);
            return true;
        }
        bit_cnt_ = 0;
        bit_buf_ = 0;
        if (in_pos_ >= in_end_) {
            refill_in();
            if (in_pos_ >= in_end_) return false;
        }
        b = in_buf_[in_pos_++];
        return true;
    }

    inline uint32_t decode_sym(const HuffTable& tab) {
        ensure_bits(15);
        uint16_t f = tab.fast[bit_buf_ & 511ULL];
        if (f != 0) {
            drop_bits(f >> 11);
            return f & 0x7FFU;
        }
        uint32_t code = 0;
        for (int len = 1; len <= tab.max_bits; ++len) {
            code = (code << 1) | static_cast<uint32_t>((bit_buf_ >> (len - 1)) & 1ULL);
            uint32_t first = tab.first_code[len];
            uint32_t cnt = tab.counts[len];
            if (code >= first && code - first < cnt) {
                drop_bits(len);
                return tab.syms[tab.first_idx[len] + (code - first)];
            }
        }
        throw std::runtime_error("Corrupt Deflate Huffman stream");
    }

    bool start_gzip_member() {
        align_byte();
        uint8_t hdr[10];
        for (int i = 0; i < 10; ++i) {
            if (!read_raw_byte(hdr[i])) {
                if (i == 0) return false; // clean EOF between concatenated gzip members
                throw std::runtime_error("Truncated gzip header");
            }
        }
        if (hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 8) {
            throw std::runtime_error("Invalid gzip member header");
        }
        uint8_t flg = hdr[3];
        if (flg & 0x04) { // FEXTRA (used by BGZF!)
            uint8_t b0 = 0, b1 = 0;
            if (!read_raw_byte(b0) || !read_raw_byte(b1)) throw std::runtime_error("Truncated FEXTRA");
            uint16_t xlen = static_cast<uint16_t>(b0 | (b1 << 8));
            uint8_t dummy;
            for (uint16_t i = 0; i < xlen; ++i) read_raw_byte(dummy);
        }
        if (flg & 0x08) { // FNAME
            uint8_t c = 1;
            while (c != 0 && read_raw_byte(c)) {}
        }
        if (flg & 0x10) { // FCOMMENT
            uint8_t c = 1;
            while (c != 0 && read_raw_byte(c)) {}
        }
        if (flg & 0x02) { // FHCRC
            uint8_t dummy;
            read_raw_byte(dummy);
            read_raw_byte(dummy);
        }
        in_member_ = true;
        final_block_ = false;
        block_mode_ = 0;
        return true;
    }

    void build_fixed_tables() {
        std::array<uint8_t, 288> ll{};
        for (int i = 0; i <= 143; ++i) ll[i] = 8;
        for (int i = 144; i <= 255; ++i) ll[i] = 9;
        for (int i = 256; i <= 279; ++i) ll[i] = 7;
        for (int i = 280; i <= 287; ++i) ll[i] = 8;
        litlen_tab_.build(ll.data(), 288);

        std::array<uint8_t, 32> dl{};
        dl.fill(5);
        dist_tab_.build(dl.data(), 32);
    }

    void build_dynamic_tables() {
        int hlit = static_cast<int>(get_bits(5)) + 257;
        int hdist = static_cast<int>(get_bits(5)) + 1;
        int hclen = static_cast<int>(get_bits(4)) + 4;
        static constexpr int CL_ORDER[19] = {
            16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
        };
        std::array<uint8_t, 19> cl_lens{};
        for (int i = 0; i < hclen; ++i) {
            cl_lens[CL_ORDER[i]] = static_cast<uint8_t>(get_bits(3));
        }
        HuffTable cl_tab;
        cl_tab.build(cl_lens.data(), 19);

        std::array<uint8_t, 320> lens{};
        int total = hlit + hdist;
        int idx = 0;
        while (idx < total) {
            uint32_t sym = decode_sym(cl_tab);
            if (sym < 16) {
                lens[idx++] = static_cast<uint8_t>(sym);
            } else if (sym == 16) {
                int rep = static_cast<int>(get_bits(2)) + 3;
                uint8_t prev = (idx > 0) ? lens[idx - 1] : 0;
                for (int r = 0; r < rep && idx < total; ++r) lens[idx++] = prev;
            } else if (sym == 17) {
                int rep = static_cast<int>(get_bits(3)) + 3;
                for (int r = 0; r < rep && idx < total; ++r) lens[idx++] = 0;
            } else {
                int rep = static_cast<int>(get_bits(7)) + 11;
                for (int r = 0; r < rep && idx < total; ++r) lens[idx++] = 0;
            }
        }
        litlen_tab_.build(lens.data(), hlit);
        dist_tab_.build(lens.data() + hlit, hdist);
    }

    bool produce_chunk() {
        if (eof_) return false;
        if (!is_gzip_) {
            if (in_pos_ >= in_end_) {
                refill_in();
                if (in_pos_ >= in_end_) {
                    eof_ = true;
                    return false;
                }
            }
            out_ptr_ = in_buf_.data();
            out_pos_ = in_pos_;
            out_end_ = in_end_;
            in_pos_ = in_end_;
            return true;
        }

        // Decompress into win_ starting from flushed_pos_ == win_pos_ up to either WIN_SIZE or wrap
        // Notice: never overwrite last 32 KiB of win_, and emit contiguous slice [flushed_pos_ .. win_pos_)!
        if (win_pos_ == WIN_SIZE) win_pos_ = 0;
        flushed_pos_ = win_pos_;
        size_t stop_at = WIN_SIZE; // stop at end of circular buffer so emitted slice is always contiguous!

        static constexpr uint16_t LEN_BASE[29] = {
            3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,
            35,43,51,59,67,83,99,115,131,163,195,227,258
        };
        static constexpr uint8_t LEN_EXTRA[29] = {
            0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,
            3,3,3,3,4,4,4,4,5,5,5,5,0
        };
        static constexpr uint16_t DIST_BASE[30] = {
            1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,
            257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577
        };
        static constexpr uint8_t DIST_EXTRA[30] = {
            0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,
            7,7,8,8,9,9,10,10,11,11,12,12,13,13
        };

        while (win_pos_ < stop_at) {
            if (pending_copy_len_ > 0) {
                while (pending_copy_len_ > 0 && win_pos_ < stop_at) {
                    size_t src = (win_pos_ - pending_copy_dist_) & WIN_MASK;
                    win_[win_pos_++] = win_[src];
                    pending_copy_len_--;
                }
                continue;
            }
            if (!in_member_) {
                if (!start_gzip_member()) {
                    eof_ = true;
                    break;
                }
            }
            if (block_mode_ == 0) {
                if (final_block_) {
                    // Skip 8-byte gzip trailer (CRC32 + ISIZE)
                    align_byte();
                    uint8_t dummy;
                    for (int i = 0; i < 8; ++i) read_raw_byte(dummy);
                    in_member_ = false;
                    continue;
                }
                final_block_ = (get_bits(1) != 0);
                uint32_t btype = get_bits(2);
                if (btype == 0) {
                    align_byte();
                    uint8_t b[4];
                    for (int i = 0; i < 4; ++i) {
                        if (!read_raw_byte(b[i])) throw std::runtime_error("Truncated stored block");
                    }
                    stored_rem_ = static_cast<size_t>(b[0] | (b[1] << 8));
                    block_mode_ = 1;
                } else if (btype == 1) {
                    build_fixed_tables();
                    block_mode_ = 2;
                } else if (btype == 2) {
                    build_dynamic_tables();
                    block_mode_ = 2;
                } else {
                    throw std::runtime_error("Invalid Deflate block type 3");
                }
            } else if (block_mode_ == 1) {
                if (stored_rem_ == 0) {
                    block_mode_ = 0;
                    continue;
                }
                uint8_t b;
                if (!read_raw_byte(b)) throw std::runtime_error("EOF inside stored block");
                win_[win_pos_++] = b;
                stored_rem_--;
            } else {
                uint32_t sym = decode_sym(litlen_tab_);
                if (sym < 256) {
                    win_[win_pos_++] = static_cast<uint8_t>(sym);
                } else if (sym == 256) {
                    block_mode_ = 0;
                } else {
                    uint32_t lidx = sym - 257;
                    size_t len = LEN_BASE[lidx] + (LEN_EXTRA[lidx] ? get_bits(LEN_EXTRA[lidx]) : 0);
                    uint32_t dsym = decode_sym(dist_tab_);
                    size_t dist = DIST_BASE[dsym] + (DIST_EXTRA[dsym] ? get_bits(DIST_EXTRA[dsym]) : 0);
                    while (len > 0 && win_pos_ < stop_at) {
                        size_t src = (win_pos_ - dist) & WIN_MASK;
                        win_[win_pos_++] = win_[src];
                        len--;
                    }
                    if (len > 0) {
                        pending_copy_len_ = len;
                        pending_copy_dist_ = dist;
                    }
                }
            }
        }

        if (win_pos_ == flushed_pos_) {
            eof_ = true;
            return false;
        }
        out_ptr_ = win_.data();
        out_pos_ = flushed_pos_;
        out_end_ = win_pos_;
        return true;
    }
};

struct RawRead {
    std::string seq;
    std::string qual;
};

// Streaming FASTQ / FASTA reader built on ByteStreamReader
class FastxReader {
public:
    explicit FastxReader(const std::filesystem::path& path) : reader_(path) {
        has_peek_ = reader_.read_line(peek_line_);
        while (has_peek_ && peek_line_.empty()) {
            has_peek_ = reader_.read_line(peek_line_);
        }
    }

    bool next(RawRead& r) {
        while (has_peek_ && peek_line_.empty()) {
            has_peek_ = reader_.read_line(peek_line_);
        }
        if (!has_peek_) return false;

        if (peek_line_[0] == '@') {
            // FASTQ record
            if (!reader_.read_line(r.seq)) { has_peek_ = false; return false; }
            std::string plus;
            if (!reader_.read_line(plus)) { has_peek_ = false; return false; }
            if (!reader_.read_line(r.qual)) { has_peek_ = false; return false; }
            has_peek_ = reader_.read_line(peek_line_);
            return true;
        } else if (peek_line_[0] == '>') {
            // Multi-line FASTA record
            r.seq.clear();
            r.qual.clear();
            std::string line;
            while (true) {
                has_peek_ = reader_.read_line(peek_line_);
                if (!has_peek_ || (!peek_line_.empty() && (peek_line_[0] == '>' || peek_line_[0] == '@'))) {
                    break;
                }
                r.seq += peek_line_;
            }
            r.qual.assign(r.seq.size(), 'I'); // default Q40 for FASTA inputs
            return true;
        } else {
            has_peek_ = reader_.read_line(peek_line_);
            return next(r);
        }
    }

    size_t read_batch(std::vector<RawRead>& batch, size_t max_reads, size_t max_bases = (1ULL << 26)) {
        size_t count = 0;
        size_t bases = 0;
        if (batch.size() < max_reads) batch.resize(max_reads);
        while (count < max_reads && bases < max_bases) {
            if (!next(batch[count])) break;
            bases += batch[count].seq.size();
            count++;
        }
        return count;
    }

private:
    ByteStreamReader reader_;
    std::string peek_line_;
    bool has_peek_ = false;
};

} // namespace sg
