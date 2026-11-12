#include "sr_assembler.hpp"
#include "fastx_io.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <unordered_set>

namespace sg {

namespace {

// Paired-end overlap adapter trimming + Phred-guided overlap error correction.
// Modifies r1 and r2 in place.
void preprocess_pair(RawRead& r1, RawRead& r2) {
    auto trim_bad_tail = [](RawRead& r) {
        while (!r.seq.empty() && !r.qual.empty()) {
            char q = r.qual.back();
            char b = r.seq.back();
            if (q <= '#' || BASE_TO_2BIT[static_cast<uint8_t>(b)] == 4) {
                r.seq.pop_back();
                r.qual.pop_back();
            } else {
                break;
            }
        }
    };
    trim_bad_tail(r1);
    trim_bad_tail(r2);

    int L1 = static_cast<int>(r1.seq.size());
    int L2 = static_cast<int>(r2.seq.size());
    if (L1 < 35 || L2 < 35) return;

    // Build RC(r2) and RC(r2.qual) on stack buffer (for typical Illumina <= 512 bp; fallback vector if longer)
    std::string rc2(L2, 'A');
    std::string rq2(L2, 'I');
    for (int i = 0; i < L2; ++i) {
        uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(r2.seq[L2 - 1 - i])];
        rc2[i] = (b < 4) ? BIT2_TO_BASE[3 ^ b] : 'N';
        rq2[i] = (i < static_cast<int>(r2.qual.size())) ? r2.qual[L2 - 1 - i] : 'I';
    }

    // Search ungapped alignment between r1 and rc2:
    // Shift d = pos_in_r1 - pos_in_rc2:
    //   d < 0: 3' adapter read-through! Insert length F = L2 + d (when d >= -L2 + 18) -> r1[0..F-1] aligns to rc2[-d .. L2-1].
    //   d >= 0: normal 3' overlap! Overlap length ovl = min(L1 - d, L2) >= 18 -> r1[d .. d+ovl-1] aligns to rc2[0 .. ovl-1].
    int best_d = INT32_MIN;
    int best_ovl = 0;
    int best_mm = 0;

    // Fast 10-mer seed index on rc2 at 4 positions to avoid O(L^2) scan on non-overlapping pairs!
    // Wait: L1=151, even checking seeded shifts or scanning candidate shifts from a 8-mer table is <50 ns!
    // Let's use 8-mer seed hits from rc2 (positions 0, 8, 16, ..., L2-8) for O(L) exact shift discovery!
    int16_t candidate_shifts[64];
    int n_cand = 0;

    // Quick 16-bit 8-mer lookup on r1
    uint16_t r1_k8_pos[65536]; // too big to zero every pair; instead hash into 64-entry mini table on stack!
    (void)r1_k8_pos;
    struct MiniSlot { uint32_t key = ~0U; int16_t pos = -1; };
    MiniSlot mini[128];
    if (L1 >= 10) {
        uint32_t k10 = 0;
        int valid = 0;
        for (int i = 0; i < L1; ++i) {
            uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(r1.seq[i])];
            if (b < 4) { k10 = ((k10 << 2) | b) & 0xFFFFFU; valid++; }
            else { valid = 0; k10 = 0; }
            if (valid >= 10 && ((i & 1) == 0)) {
                uint32_t slot = ((k10 * 2654435761U) >> 25) & 127U;
                mini[slot] = {k10, static_cast<int16_t>(i - 9)};
            }
        }
        uint32_t rk10 = 0;
        valid = 0;
        for (int j = 0; j < L2; ++j) {
            uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(rc2[j])];
            if (b < 4) { rk10 = ((rk10 << 2) | b) & 0xFFFFFU; valid++; }
            else { valid = 0; rk10 = 0; }
            if (valid >= 10) {
                uint32_t slot = ((rk10 * 2654435761U) >> 25) & 127U;
                if (mini[slot].key == rk10) {
                    int16_t d = static_cast<int16_t>(mini[slot].pos - (j - 9));
                    bool dup = false;
                    for (int c = 0; c < n_cand; ++c) if (candidate_shifts[c] == d) { dup = true; break; }
                    if (!dup && n_cand < 64) candidate_shifts[n_cand++] = d;
                }
            }
        }
    }

    for (int ci = 0; ci < n_cand; ++ci) {
        int d = candidate_shifts[ci];
        int i0 = std::max(0, d);
        int j0 = std::max(0, -d);
        int ovl = std::min(L1 - i0, L2 - j0);
        if (ovl < 16) continue;
        int max_mm = std::max(1, ovl / 12); // >= 91.7% identity required
        int mm = 0;
        for (int k = 0; k < ovl; ++k) {
            if (r1.seq[i0 + k] != rc2[j0 + k]) {
                if (++mm > max_mm) break;
            }
        }
        if (mm <= max_mm) {
            // Require slightly longer overlap (20 bp) unless adapter read-through is confirmed by adapter bases
            if (d < 0 && ovl < 20) {
                // Check if overhang in r1 starts with adapter (AGATCG / CTGTCT)
                bool has_adap = false;
                if (i0 + ovl + 4 <= L1) {
                    std::string_view tail(r1.seq.data() + i0 + ovl, std::min(6, L1 - (i0 + ovl)));
                    if (tail.starts_with("AGAT") || tail.starts_with("CTGT")) has_adap = true;
                }
                if (!has_adap) continue;
            } else if (d >= 0 && (ovl < 30 || mm * 16 > ovl)) {
                continue;
            }
            if (ovl > best_ovl || (ovl == best_ovl && mm < best_mm)) {
                best_d = d;
                best_ovl = ovl;
                best_mm = mm;
            }
        }
    }

    if (best_d != INT32_MIN) {
        int i0 = std::max(0, best_d);
        int j0 = std::max(0, -best_d);
        // Correct discrepant bases in BOTH mates inside verified overlap using Phred quality differentials,
        // while keeping R1 and R2 as paired mates (eliminates false repeat-merge deletions & preserves PE links)!
        for (int k = 0; k < best_ovl; ++k) {
            int p1 = i0 + k;
            int p2_rc = j0 + k;
            int p2 = L2 - 1 - p2_rc;
            char c1 = r1.seq[p1];
            char c2_rc = rc2[p2_rc];
            char q1 = (p1 < (int)r1.qual.size()) ? r1.qual[p1] : 'F';
            char q2 = rq2[p2_rc];
            if (c1 != c2_rc) {
                if (q2 >= q1 + 4 && BASE_TO_2BIT[(uint8_t)c2_rc] < 4) {
                    r1.seq[p1] = c2_rc;
                    if (p1 < (int)r1.qual.size()) r1.qual[p1] = q2;
                } else if (q1 >= q2 + 4 && BASE_TO_2BIT[(uint8_t)c1] < 4) {
                    r2.seq[p2] = BIT2_TO_BASE[3 ^ BASE_TO_2BIT[(uint8_t)c1]];
                    if (p2 < (int)r2.qual.size()) r2.qual[p2] = q1;
                }
            } else {
                char boosted = static_cast<char>(std::min<int>('I', std::max(q1, q2) + 6));
                if (p1 < (int)r1.qual.size()) r1.qual[p1] = boosted;
                if (p2 < (int)r2.qual.size()) r2.qual[p2] = boosted;
            }
        }
        if (best_d < 0) {
            // Adapter read-through: fragment is [0 .. best_ovl) on r1
            int frag_len = i0 + best_ovl;
            if (frag_len < L1) {
                r1.seq.resize(frag_len);
                if ((int)r1.qual.size() > frag_len) r1.qual.resize(frag_len);
            }
            r2.seq.clear();
            r2.qual.clear();
            return;
        } else {
            // High-confidence >= 30 bp 3' overlap (>= 93.8% identity): merge into HQ super-read up to ~272 bp!
            int prefix_len = i0 + best_ovl;
            if ((int)r1.seq.size() > prefix_len) r1.seq.resize(prefix_len);
            if ((int)r1.qual.size() > prefix_len) r1.qual.resize(prefix_len);
            if (best_ovl < L2) {
                r1.seq.append(rc2, best_ovl, L2 - best_ovl);
                r1.qual.append(rq2, best_ovl, L2 - best_ovl);
            }
            r2.seq.clear();
            r2.qual.clear();
            return;
        }
    }

    // Fallback explicit TruSeq / Nextera adapter scan for pairs that didn't align (e.g. errors or very short adapter tail)
    auto strip_known_adapter = [](RawRead& r) {
        static constexpr std::string_view ADAPTERS[] = {
            "AGATCGGAAGAGC",       // Illumina TruSeq Universal / Indexed
            "CTGTCTCTTATACACATCT", // Nextera Transposase
            "TGGAATTCTCGGGTGCCA"   // Illumina Small RNA
        };
        int L = static_cast<int>(r.seq.size());
        int cut = L;
        for (auto adap : ADAPTERS) {
            int alen = static_cast<int>(adap.size());
            // Full or internal match with <= 1 mismatch
            for (int pos = 16; pos <= L - 9; ++pos) {
                int cmp_len = std::min(alen, L - pos);
                int max_m = (cmp_len >= 12) ? 1 : 0;
                int m = 0;
                for (int k = 0; k < cmp_len; ++k) {
                    if (r.seq[pos + k] != adap[k]) {
                        if (++m > max_m) break;
                    }
                }
                if (m <= max_m) {
                    cut = std::min(cut, pos);
                    break;
                }
            }
        }
        if (cut < L) {
            r.seq.resize(cut);
            if ((int)r.qual.size() > cut) r.qual.resize(cut);
        }
    };
    strip_known_adapter(r1);
    strip_known_adapter(r2);
}

// ============================================================================
// Partitioned Open-Addressed K-mer Table + Bidirected Unitig Graph Engine
// ============================================================================

template <size_t NW>
struct KmerEntry {
    KmerWord<NW> key{};
    uint32_t id = ~0U; // dense ID in solid k-mer vector, ~0U = empty slot
};

template <size_t NW>
class ShardedKmerIndex {
public:
    static constexpr size_t NUM_SHARDS = 64;
    static constexpr size_t SHARD_SHIFT = 58; // top 6 bits of 64-bit hash

    struct SolidNode {
        KmerWord<NW> kmer;
        uint32_t uniq_next[2] = {~0U, ~0U}; // cached (next_uid<<1)|next_dir when out_deg == 1
        uint16_t count = 0;
        uint8_t adj = 0;     // bits 0..3: out from (u,0); bits 4..7: out from (u,1)
        uint8_t visited = 0;
    };

    std::vector<SolidNode> nodes;

    void build_from_reads_and_contigs(
        const PackedReadStore& reads,
        const std::vector<Contig>& prev_contigs,
        int k,
        bool rescue_mercy,
        int threads)
    {
        auto t0 = std::chrono::steady_clock::now();
        // Step 1: 256 MB 8-bit saturating sketch filter to filter singleton error k-mers in O(1) RAM!
        // Uses 2 hash functions (2-hash Counting Bloom Filter) -> dramatically lowers false-positive collision rate!
        const size_t FILTER_BITS = 28; // 256M bytes = 256 MiB
        const size_t FILTER_SIZE = 1ULL << FILTER_BITS;
        const size_t FILTER_MASK = FILTER_SIZE - 1;
        std::vector<uint8_t> sketch(FILTER_SIZE, 0);

        auto bump_sketch = [&](uint64_t h1, uint8_t inc) {
            uint64_t h2 = splitmix64(h1 ^ 0xd6e8feb86659fd93ULL);
            size_t idx1 = h1 & FILTER_MASK;
            size_t idx2 = h2 & FILTER_MASK;
            auto sat_add = [&](size_t idx) {
                uint8_t cur = __atomic_load_n(&sketch[idx], __ATOMIC_RELAXED);
                while (cur < 250) {
                    uint8_t nxt = static_cast<uint8_t>(std::min<int>(250, cur + inc));
                    if (__atomic_compare_exchange_n(&sketch[idx], &cur, nxt, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) break;
                }
            };
            sat_add(idx1);
            sat_add(idx2);
        };

        auto query_sketch = [&](uint64_t h1) -> uint8_t {
            uint64_t h2 = splitmix64(h1 ^ 0xd6e8feb86659fd93ULL);
            uint8_t c1 = sketch[h1 & FILTER_MASK];
            uint8_t c2 = sketch[h2 & FILTER_MASK];
            return std::min(c1, c2);
        };

        // Pass 1A: populate sketch from reads
        #pragma omp parallel for num_threads(threads) schedule(static, 4096)
        for (size_t rid = 0; rid < reads.size(); ++rid) {
            uint32_t len = reads.lengths[rid];
            if ((int)len < k) continue;
            KmerWord<NW> fwd{}, rev{};
            for (int i = 0; i < k - 1; ++i) {
                uint8_t b = reads.get_base(rid, i);
                fwd.shift_left_add(b, k);
                rev.shift_right_add(3 ^ b, k);
            }
            for (uint32_t i = k - 1; i < len; ++i) {
                uint8_t b = reads.get_base(rid, i);
                fwd.shift_left_add(b, k);
                rev.shift_right_add(3 ^ b, k);
                KmerWord<NW> canon = (fwd < rev) ? fwd : rev;
                bump_sketch(canon.hash(), 1);
            }
        }

        // Pass 1B: populate sketch from previous-k contigs (always solid >= 2!)
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
        for (size_t cid = 0; cid < prev_contigs.size(); ++cid) {
            const std::string& s = prev_contigs[cid].seq;
            if ((int)s.size() < k) continue;
            uint8_t wt = static_cast<uint8_t>(std::clamp<int>((int)std::round(prev_contigs[cid].cov), 2, 200));
            KmerWord<NW> fwd{}, rev{};
            for (int i = 0; i < k - 1; ++i) {
                uint8_t b = encode_base(s[i]) & 3;
                fwd.shift_left_add(b, k);
                rev.shift_right_add(3 ^ b, k);
            }
            for (size_t i = k - 1; i < s.size(); ++i) {
                uint8_t b = encode_base(s[i]) & 3;
                fwd.shift_left_add(b, k);
                rev.shift_right_add(3 ^ b, k);
                KmerWord<NW> canon = (fwd < rev) ? fwd : rev;
                bump_sketch(canon.hash(), wt);
            }
        }

        // Pass 2: Stream solid k-mers (sketch >= 2) through per-thread L1 combiners + 256-item shard flush buffers
        // directly into 64 independent shard hash tables! Uses O(distinct solid k-mers) RAM (~2-3 GB even on 3 Gbp!)
        // instead of buffering hundreds of millions of duplicate occurrences!
        struct Item {
            KmerWord<NW> kmer;
            uint16_t wt;
        };

        std::vector<std::vector<KmerEntry<NW>>> sh_tabs(NUM_SHARDS);
        std::vector<std::vector<SolidNode>> shard_nodes(NUM_SHARDS);
        std::array<omp_lock_t, NUM_SHARDS> sh_locks{};
        for (size_t s = 0; s < NUM_SHARDS; ++s) {
            omp_init_lock(&sh_locks[s]);
            sh_tabs[s].assign(4096, KmerEntry<NW>{});
            shard_nodes[s].reserve(2048);
        }

        auto flush_shard_batch = [&](size_t s, std::vector<Item>& batch, bool is_contig_cov) {
            if (batch.empty()) return;
            omp_set_lock(&sh_locks[s]);
            auto& tab = sh_tabs[s];
            auto& lnodes = shard_nodes[s];
            size_t mask = tab.size() - 1;
            auto rehash = [&]() {
                size_t new_cap = tab.size() * 2;
                std::vector<KmerEntry<NW>> ntab(new_cap);
                size_t nmask = new_cap - 1;
                for (const auto& e : tab) {
                    if (e.id != ~0U) {
                        size_t sl = e.key.hash() & nmask;
                        while (ntab[sl].id != ~0U) sl = (sl + 1) & nmask;
                        ntab[sl] = e;
                    }
                }
                tab.swap(ntab);
                mask = nmask;
            };
            for (const auto& item : batch) {
                if ((lnodes.size() + 1) * 10 >= tab.size() * 7) rehash();
                size_t sl = item.kmer.hash() & mask;
                while (true) {
                    if (tab[sl].id == ~0U) {
                        uint32_t nid = static_cast<uint32_t>(lnodes.size());
                        tab[sl] = {item.kmer, nid};
                        lnodes.push_back({item.kmer, {~0U, ~0U}, item.wt, 0, 0});
                        break;
                    } else if (tab[sl].key == item.kmer) {
                        uint32_t nid = tab[sl].id;
                        if (is_contig_cov) {
                            lnodes[nid].count = std::max<uint16_t>(lnodes[nid].count, item.wt);
                        } else {
                            uint32_t nc = static_cast<uint32_t>(lnodes[nid].count) + item.wt;
                            lnodes[nid].count = static_cast<uint16_t>(std::min<uint32_t>(65534, nc));
                        }
                        break;
                    }
                    sl = (sl + 1) & mask;
                }
            }
            omp_unset_lock(&sh_locks[s]);
            batch.clear();
        };

        #pragma omp parallel num_threads(threads)
        {
            // 2048-entry direct-mapped L1 combiner cache per thread (absorbs high-depth redundant k-mers lock-free!)
            constexpr size_t COMB_SIZE = 2048;
            constexpr size_t COMB_MASK = COMB_SIZE - 1;
            std::vector<Item> comb(COMB_SIZE, Item{KmerWord<NW>{}, 0});
            std::array<std::vector<Item>, NUM_SHARDS> local_buf;
            for (size_t s = 0; s < NUM_SHARDS; ++s) local_buf[s].reserve(256);

            auto emit_kmer = [&](const KmerWord<NW>& canon, uint64_t h, uint16_t wt) {
                size_t cslot = (h >> 11) & COMB_MASK;
                auto& ce = comb[cslot];
                if (ce.wt == 0) {
                    ce = {canon, wt};
                    return;
                }
                if (ce.kmer == canon) {
                    uint32_t nw = uint32_t(ce.wt) + wt;
                    if (nw <= 60000) {
                        ce.wt = static_cast<uint16_t>(nw);
                        return;
                    }
                }
                // Evict ce into its shard mini-buffer
                size_t ev_s = ce.kmer.hash() >> SHARD_SHIFT;
                local_buf[ev_s].push_back(ce);
                if (local_buf[ev_s].size() >= 256) {
                    flush_shard_batch(ev_s, local_buf[ev_s], false);
                }
                ce = {canon, wt};
            };

            #pragma omp for schedule(static, 4096)
            for (size_t rid = 0; rid < reads.size(); ++rid) {
                uint32_t len = reads.lengths[rid];
                if ((int)len < k) continue;
                KmerWord<NW> fwd{}, rev{};
                for (int i = 0; i < k - 1; ++i) {
                    uint8_t b = reads.get_base(rid, i);
                    fwd.shift_left_add(b, k);
                    rev.shift_right_add(3 ^ b, k);
                }
                for (uint32_t i = k - 1; i < len; ++i) {
                    uint8_t b = reads.get_base(rid, i);
                    fwd.shift_left_add(b, k);
                    rev.shift_right_add(3 ^ b, k);
                    KmerWord<NW> canon = (fwd < rev) ? fwd : rev;
                    uint64_t h = canon.hash();
                    if (query_sketch(h) >= 2) {
                        emit_kmer(canon, h, 1);
                    }
                }
            }

            // Drain read combiners & buffers BEFORE carrying prev_contigs coverage (prevents count inflation!)
            for (size_t c = 0; c < COMB_SIZE; ++c) {
                if (comb[c].wt > 0) {
                    size_t s = comb[c].kmer.hash() >> SHARD_SHIFT;
                    local_buf[s].push_back(comb[c]);
                    if (local_buf[s].size() >= 256) flush_shard_batch(s, local_buf[s], false);
                    comb[c].wt = 0;
                }
            }
            for (size_t s = 0; s < NUM_SHARDS; ++s) {
                if (!local_buf[s].empty()) flush_shard_batch(s, local_buf[s], false);
            }
            #pragma omp barrier

            #pragma omp for schedule(dynamic, 16)
            for (size_t cid = 0; cid < prev_contigs.size(); ++cid) {
                const std::string& seq = prev_contigs[cid].seq;
                if ((int)seq.size() < k) continue;
                uint16_t wt = static_cast<uint16_t>(std::clamp<int>((int)std::lround(prev_contigs[cid].cov), 2, 50000));
                KmerWord<NW> fwd{}, rev{};
                for (int i = 0; i < k - 1; ++i) {
                    uint8_t b = encode_base(seq[i]) & 3;
                    fwd.shift_left_add(b, k);
                    rev.shift_right_add(3 ^ b, k);
                }
                for (size_t i = k - 1; i < seq.size(); ++i) {
                    uint8_t b = encode_base(seq[i]) & 3;
                    fwd.shift_left_add(b, k);
                    rev.shift_right_add(3 ^ b, k);
                    KmerWord<NW> canon = (fwd < rev) ? fwd : rev;
                    size_t s = canon.hash() >> SHARD_SHIFT;
                    local_buf[s].push_back({canon, wt});
                    if (local_buf[s].size() >= 256) flush_shard_batch(s, local_buf[s], true);
                }
            }
            for (size_t s = 0; s < NUM_SHARDS; ++s) {
                if (!local_buf[s].empty()) flush_shard_batch(s, local_buf[s], true);
            }
        }

        // Free sketch & temporary shard lookup tables, filter exact count >= 2
        std::vector<uint8_t>().swap(sketch);
        for (size_t s = 0; s < NUM_SHARDS; ++s) {
            omp_destroy_lock(&sh_locks[s]);
            std::vector<KmerEntry<NW>>().swap(sh_tabs[s]);
        }

        shards_.resize(NUM_SHARDS);
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
        for (size_t s = 0; s < NUM_SHARDS; ++s) {
            auto& lnodes = shard_nodes[s];
            size_t w = 0;
            for (size_t i = 0; i < lnodes.size(); ++i) {
                if (lnodes[i].count >= 2) {
                    lnodes[i].visited = 0;
                    lnodes[w++] = lnodes[i];
                }
            }
            lnodes.resize(w);
        }

        // Flatten shard_nodes into global `nodes` and build global shard hash tables
        rebuild_global_index(shard_nodes, k, threads);

        // Optional Step 3: HQ Mercy k-mer rescue (bridges single-read coverage dips & shallow repeat junctions across all k!)
        if (rescue_mercy && !nodes.empty()) {
            compute_adjacency(k, threads);
            std::vector<std::vector<std::vector<KmerWord<NW>>>> mercy_tl(
                threads, std::vector<std::vector<KmerWord<NW>>>(NUM_SHARDS));

            #pragma omp parallel num_threads(threads)
            {
                int tid = omp_get_thread_num();
                std::vector<KmerWord<NW>> rk_canon;
                std::vector<uint8_t> rk_dir;
                std::vector<uint32_t> rk_id;
                std::vector<uint8_t> rk_hq;

                #pragma omp for schedule(static, 4096)
                for (size_t rid = 0; rid < reads.size(); ++rid) {
                    uint32_t len = reads.lengths[rid];
                    if ((int)len < k + 2) continue;
                    uint32_t nk = len - k + 1;
                    rk_canon.resize(nk);
                    rk_dir.resize(nk);
                    rk_id.resize(nk);
                    rk_hq.resize(nk);

                    KmerWord<NW> fwd{}, rev{};
                    int hq_run = 0;
                    for (int i = 0; i < k - 1; ++i) {
                        uint8_t b = reads.get_base(rid, i);
                        fwd.shift_left_add(b, k);
                        rev.shift_right_add(3 ^ b, k);
                        hq_run = reads.is_hq(rid, i) ? (hq_run + 1) : 0;
                    }
                    for (uint32_t p = 0; p < nk; ++p) {
                        uint32_t base_idx = p + k - 1;
                        uint8_t b = reads.get_base(rid, base_idx);
                        fwd.shift_left_add(b, k);
                        rev.shift_right_add(3 ^ b, k);
                        hq_run = reads.is_hq(rid, base_idx) ? (hq_run + 1) : 0;
                        bool d0 = (fwd < rev);
                        rk_canon[p] = d0 ? fwd : rev;
                        rk_dir[p] = d0 ? 0 : 1;
                        rk_id[p] = find_id(rk_canon[p]);
                        rk_hq[p] = (hq_run >= k) ? 1 : 0;
                    }

                    // Rescue HQ gap of 1..220 missing k-mers on low-coverage strata (endpoint count <= 14)
                    // ONLY when BOTH flanking solid k-mers are strict dead ends AND EVERY rescued k-mer is HQ!
                    uint32_t p = 0;
                    while (p + 1 < nk) {
                        if (rk_id[p] != ~0U && rk_id[p + 1] == ~0U) {
                            uint32_t uid_l = rk_id[p];
                            uint8_t dir_l = rk_dir[p];
                            uint8_t out_l = (dir_l == 0) ? (nodes[uid_l].adj & 0xF) : ((nodes[uid_l].adj >> 4) & 0xF);
                            if (out_l == 0 && nodes[uid_l].count <= 14) {
                                uint32_t q = p + 1;
                                bool all_hq = true;
                                while (q < nk && rk_id[q] == ~0U && (q - p) <= 220) {
                                    if (!rk_hq[q]) all_hq = false;
                                    q++;
                                }
                                if (all_hq && q < nk && rk_id[q] != ~0U && (q - p) <= 220) {
                                    uint32_t uid_r = rk_id[q];
                                    uint8_t dir_r = rk_dir[q];
                                    uint8_t in_r = ((dir_r ^ 1) == 0) ? (nodes[uid_r].adj & 0xF) : ((nodes[uid_r].adj >> 4) & 0xF);
                                    if (in_r == 0 && uid_l != uid_r && nodes[uid_r].count <= 14) {
                                        for (uint32_t m = p + 1; m < q; ++m) {
                                            uint64_t h = rk_canon[m].hash();
                                            mercy_tl[tid][h >> SHARD_SHIFT].push_back(rk_canon[m]);
                                        }
                                    }
                                }
                                p = q;
                                continue;
                            }
                        }
                        p++;
                    }
                }
            }

            // Merge rescued mercy k-mers into shard_nodes and rebuild index
            size_t rescued_total = 0;
            std::vector<std::vector<SolidNode>> new_shards(NUM_SHARDS);
            size_t cur_off = 0;
            for (size_t s = 0; s < NUM_SHARDS; ++s) {
                size_t cnt = shard_counts_[s];
                new_shards[s].assign(nodes.begin() + cur_off, nodes.begin() + cur_off + cnt);
                cur_off += cnt;
            }
            #pragma omp parallel for num_threads(threads) reduction(+:rescued_total)
            for (size_t s = 0; s < NUM_SHARDS; ++s) {
                std::vector<KmerWord<NW>> cand;
                for (int t = 0; t < threads; ++t) {
                    cand.insert(cand.end(), mercy_tl[t][s].begin(), mercy_tl[t][s].end());
                }
                if (cand.empty()) continue;
                std::sort(cand.begin(), cand.end());
                cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
                for (const auto& km : cand) {
                    if (find_id_in_shard(s, km) == ~0U) {
                        new_shards[s].push_back({km, {~0U, ~0U}, 1, 0, 0});
                        rescued_total++;
                    }
                }
            }
            if (rescued_total > 0) {
                rebuild_global_index(new_shards, k, threads);
            }
            std::cerr << "[StrataGraph-SR] k=" << k << " solid+mercy nodes=" << nodes.size()
                      << " (rescued=" << rescued_total << ") in "
                      << std::fixed << std::setprecision(2) << elapsed_sec(t0) << "s\n";
        } else {
            std::cerr << "[StrataGraph-SR] k=" << k << " solid nodes=" << nodes.size()
                      << " in " << std::fixed << std::setprecision(2) << elapsed_sec(t0) << "s\n";
        }

        compute_adjacency(k, threads);
    }

    inline uint32_t find_id(const KmerWord<NW>& canon) const noexcept {
        uint64_t h = canon.hash();
        size_t s = h >> SHARD_SHIFT;
        const auto& tab = shards_[s];
        if (tab.empty()) return ~0U;
        size_t mask = tab.size() - 1;
        size_t slot = h & mask;
        while (tab[slot].id != ~0U) {
            if (tab[slot].key == canon) return tab[slot].id;
            slot = (slot + 1) & mask;
        }
        return ~0U;
    }

    // Step from state (uid, dir) with base b in {0..3} -> returns {next_uid, next_dir} or {~0U, 0}
    inline std::pair<uint32_t, uint8_t> step_forward(uint32_t uid, uint8_t dir, uint8_t b, int k) const noexcept {
        KmerWord<NW> cur = (dir == 0) ? nodes[uid].kmer : nodes[uid].kmer.revcomp(k);
        cur.shift_left_add(b, k);
        KmerWord<NW> rc = cur.revcomp(k);
        bool d0 = (cur < rc);
        KmerWord<NW> canon = d0 ? cur : rc;
        uint32_t nid = find_id(canon);
        return {nid, static_cast<uint8_t>(d0 ? 0 : 1)};
    }

private:
    std::vector<std::vector<KmerEntry<NW>>> shards_;
    std::array<size_t, NUM_SHARDS> shard_counts_{};

    inline uint32_t find_id_in_shard(size_t s, const KmerWord<NW>& canon) const noexcept {
        const auto& tab = shards_[s];
        if (tab.empty()) return ~0U;
        size_t mask = tab.size() - 1;
        size_t slot = canon.hash() & mask;
        while (tab[slot].id != ~0U) {
            if (tab[slot].key == canon) return tab[slot].id;
            slot = (slot + 1) & mask;
        }
        return ~0U;
    }

    void rebuild_global_index(std::vector<std::vector<SolidNode>>& shard_nodes, int /*k*/, int threads) {
        std::array<size_t, NUM_SHARDS + 1> offsets{};
        for (size_t s = 0; s < NUM_SHARDS; ++s) {
            shard_counts_[s] = shard_nodes[s].size();
            offsets[s + 1] = offsets[s] + shard_nodes[s].size();
        }
        nodes.resize(offsets[NUM_SHARDS]);

        #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
        for (size_t s = 0; s < NUM_SHARDS; ++s) {
            size_t base = offsets[s];
            size_t cnt = shard_nodes[s].size();
            for (size_t i = 0; i < cnt; ++i) {
                nodes[base + i] = shard_nodes[s][i];
            }
            std::vector<SolidNode>().swap(shard_nodes[s]);

            if (cnt == 0) {
                shards_[s].clear();
                continue;
            }
            size_t cap = 64;
            while (cap * 7 < (cnt + 1) * 10) cap <<= 1;
            shards_[s].assign(cap, KmerEntry<NW>{});
            size_t mask = cap - 1;
            for (size_t i = 0; i < cnt; ++i) {
                uint32_t gid = static_cast<uint32_t>(base + i);
                const auto& km = nodes[gid].kmer;
                size_t slot = km.hash() & mask;
                while (shards_[s][slot].id != ~0U) slot = (slot + 1) & mask;
                shards_[s][slot] = {km, gid};
            }
        }
    }

    inline uint32_t find_id_with_hash(const KmerWord<NW>& canon, uint64_t h) const noexcept {
        size_t s = h >> SHARD_SHIFT;
        const auto& tab = shards_[s];
        if (tab.empty()) return ~0U;
        size_t mask = tab.size() - 1;
        size_t slot = h & mask;
        while (tab[slot].id != ~0U) {
            if (tab[slot].key == canon) return tab[slot].id;
            slot = (slot + 1) & mask;
        }
        return ~0U;
    }

    inline void prefetch_hash(uint64_t h) const noexcept {
        size_t s = h >> SHARD_SHIFT;
        const auto& tab = shards_[s];
        if (!tab.empty()) {
            __builtin_prefetch(&tab[h & (tab.size() - 1)], 0, 1);
        }
    }

    void compute_adjacency(int k, int threads) {
        constexpr size_t BATCH_U = 8;
        #pragma omp parallel for num_threads(threads) schedule(static, 512)
        for (size_t base_u = 0; base_u < nodes.size(); base_u += BATCH_U) {
            size_t cnt = std::min(BATCH_U, nodes.size() - base_u);
            KmerWord<NW> c0[BATCH_U][4], c1[BATCH_U][4];
            uint64_t h0[BATCH_U][4], h1[BATCH_U][4];
            uint8_t d0_arr[BATCH_U][4], d1_arr[BATCH_U][4];

            for (size_t i = 0; i < cnt; ++i) {
                KmerWord<NW> fwd = nodes[base_u + i].kmer;
                KmerWord<NW> rev = fwd.revcomp(k);
                for (uint8_t b = 0; b < 4; ++b) {
                    KmerWord<NW> nf = fwd;
                    nf.shift_left_add(b, k);
                    KmerWord<NW> nfrc = nf.revcomp(k);
                    bool d0 = (nf < nfrc);
                    c0[i][b] = d0 ? nf : nfrc;
                    d0_arr[i][b] = d0 ? 0U : 1U;
                    h0[i][b] = c0[i][b].hash();
                    prefetch_hash(h0[i][b]);

                    KmerWord<NW> nr = rev;
                    nr.shift_left_add(b, k);
                    KmerWord<NW> nrrc = nr.revcomp(k);
                    bool d1 = (nr < nrrc);
                    c1[i][b] = d1 ? nr : nrrc;
                    d1_arr[i][b] = d1 ? 0U : 1U;
                    h1[i][b] = c1[i][b].hash();
                    prefetch_hash(h1[i][b]);
                }
            }

            for (size_t i = 0; i < cnt; ++i) {
                size_t u = base_u + i;
                uint8_t mask = 0;
                uint32_t u_next0 = ~0U, u_next1 = ~0U;
                for (uint8_t b = 0; b < 4; ++b) {
                    uint32_t nid0 = find_id_with_hash(c0[i][b], h0[i][b]);
                    if (nid0 != ~0U) {
                        mask |= (1U << b);
                        u_next0 = (nid0 << 1) | d0_arr[i][b];
                    }
                    uint32_t nid1 = find_id_with_hash(c1[i][b], h1[i][b]);
                    if (nid1 != ~0U) {
                        mask |= (1U << (b + 4));
                        u_next1 = (nid1 << 1) | d1_arr[i][b];
                    }
                }
                nodes[u].adj = mask;
                nodes[u].uniq_next[0] = (__builtin_popcount(mask & 0xF) == 1) ? u_next0 : ~0U;
                nodes[u].uniq_next[1] = (__builtin_popcount((mask >> 4) & 0xF) == 1) ? u_next1 : ~0U;
                nodes[u].visited = 0;
            }
        }
    }
};

// ============================================================================
// Compacted Bidirected Unitig Graph
// ============================================================================

struct UnitigEdge {
    uint32_t to = 0;
    uint8_t to_dir = 0; // 0 = enters 5' of forward `to`, 1 = enters 5' of RC(`to`)
    bool operator==(const UnitigEdge& o) const noexcept { return to == o.to && to_dir == o.to_dir; }
};

struct UnitigNode {
    std::string seq;
    double cov = 1.0;
    bool alive = true;
    bool circular = false;
    // out[0]: outgoing from 3' end of forward seq
    // out[1]: outgoing from 3' end of RC(seq)  [== incoming to 5' end of forward seq, reversed!]
    std::vector<UnitigEdge> out[2];
};

class BidirectedGraph {
public:
    int k = 31;
    std::vector<UnitigNode> unitigs;

    inline std::string get_seq(uint32_t u, uint8_t dir) const {
        return (dir == 0) ? unitigs[u].seq : revcomp_str(unitigs[u].seq);
    }

    void add_directed_edge(uint32_t u, uint8_t du, uint32_t v, uint8_t dv) {
        UnitigEdge fwd{v, dv};
        auto& o1 = unitigs[u].out[du];
        if (std::find(o1.begin(), o1.end(), fwd) == o1.end()) o1.push_back(fwd);

        // Twin reverse-complement edge: (v, dv^1) -> (u, du^1)
        UnitigEdge rev{u, static_cast<uint8_t>(du ^ 1)};
        auto& o2 = unitigs[v].out[dv ^ 1];
        if (std::find(o2.begin(), o2.end(), rev) == o2.end()) o2.push_back(rev);
    }

    void remove_directed_edge(uint32_t u, uint8_t du, uint32_t v, uint8_t dv) {
        auto& o1 = unitigs[u].out[du];
        o1.erase(std::remove(o1.begin(), o1.end(), UnitigEdge{v, dv}), o1.end());

        auto& o2 = unitigs[v].out[dv ^ 1];
        o2.erase(std::remove(o2.begin(), o2.end(), UnitigEdge{u, static_cast<uint8_t>(du ^ 1)}), o2.end());
    }

    void delete_unitig(uint32_t u) {
        if (!unitigs[u].alive) return;
        for (uint8_t d = 0; d < 2; ++d) {
            auto edges = unitigs[u].out[d];
            for (auto e : edges) {
                remove_directed_edge(u, d, e.to, e.to_dir);
            }
        }
        unitigs[u].alive = false;
        unitigs[u].seq.clear();
    }

    // Compact all unambiguous 1-to-1 chains (u, du) -> (v, dv)
    size_t compact_chains() {
        size_t merged = 0;
        bool progress = true;
        while (progress) {
            progress = false;
            for (uint32_t u = 0; u < unitigs.size(); ++u) {
                if (!unitigs[u].alive || unitigs[u].circular) continue;
                for (uint8_t du = 0; du < 2; ++du) {
                    while (unitigs[u].alive && !unitigs[u].circular && unitigs[u].out[du].size() == 1) {
                        UnitigEdge e = unitigs[u].out[du][0];
                        uint32_t v = e.to;
                        uint8_t dv = e.to_dir;
                        if (!unitigs[v].alive || unitigs[v].circular) break;
                        if (v == u) {
                            if (dv == du && unitigs[u].out[du ^ 1].size() == 1) {
                                // Pure self-circle! Trim (k-1) self-overlap so circular molecule has exact 1x length!
                                if ((int)unitigs[u].seq.size() > k - 1) {
                                    unitigs[u].seq.resize(unitigs[u].seq.size() - (k - 1));
                                }
                                unitigs[u].circular = true;
                                unitigs[u].out[0].clear();
                                unitigs[u].out[1].clear();
                            }
                            break;
                        }
                        // Check in-degree of (v, dv) == out-degree of (v, dv^1)
                        if (unitigs[v].out[dv ^ 1].size() != 1) break;

                        // Merge (v, dv) onto 3' end of (u, du)!
                        std::string u_seq = get_seq(u, du);
                        std::string v_seq = get_seq(v, dv);
                        size_t w_u = u_seq.size() - k + 1;
                        size_t w_v = v_seq.size() - k + 1;
                        double new_cov = (unitigs[u].cov * w_u + unitigs[v].cov * w_v) / double(w_u + w_v);
                        u_seq.append(v_seq, k - 1, std::string::npos);

                        // Save outgoing edges from (v, dv) and incoming edges to (u, du) [== out of (u, du^1)]
                        auto v_out = unitigs[v].out[dv];
                        auto u_back = unitigs[u].out[du ^ 1];

                        // Unlink v completely and u's old edges
                        delete_unitig(v);
                        for (uint8_t d = 0; d < 2; ++d) {
                            auto old = unitigs[u].out[d];
                            for (auto oe : old) remove_directed_edge(u, d, oe.to, oe.to_dir);
                        }

                        // Store merged sequence in forward orientation of u:
                        // If du == 0, u_seq is already forward; if du == 1, u_seq is RC, so store revcomp(u_seq)!
                        if (du == 0) {
                            unitigs[u].seq = std::move(u_seq);
                            unitigs[u].cov = new_cov;
                            for (auto nb : v_out) {
                                if (nb.to != v) add_directed_edge(u, 0, nb.to, nb.to_dir);
                            }
                            for (auto pb : u_back) {
                                if (pb.to != v) add_directed_edge(u, 1, pb.to, pb.to_dir);
                            }
                        } else {
                            unitigs[u].seq = revcomp_str(u_seq);
                            unitigs[u].cov = new_cov;
                            for (auto nb : v_out) {
                                if (nb.to != v) add_directed_edge(u, 1, nb.to, nb.to_dir);
                            }
                            for (auto pb : u_back) {
                                if (pb.to != v) add_directed_edge(u, 0, pb.to, pb.to_dir);
                            }
                        }
                        merged++;
                        progress = true;
                    }
                }
            }
        }
        return merged;
    }

    bool merge_dead_end_pair(uint32_t u, uint8_t du, uint32_t v, uint8_t dv, int ovl) {
        if (u == v || !unitigs[u].alive || !unitigs[v].alive || unitigs[u].circular || unitigs[v].circular) return false;
        if (!unitigs[u].out[du].empty() || !unitigs[v].out[dv ^ 1].empty()) return false;
        std::string u_seq = get_seq(u, du);
        std::string v_seq = get_seq(v, dv);
        if (ovl < 0 || ovl >= (int)u_seq.size() || ovl >= (int)v_seq.size()) return false;

        size_t w_u = u_seq.size();
        size_t w_v = v_seq.size();
        double new_cov = (unitigs[u].cov * w_u + unitigs[v].cov * w_v) / double(w_u + w_v);
        u_seq.append(v_seq, ovl, std::string::npos);

        auto v_out = unitigs[v].out[dv];
        auto u_back = unitigs[u].out[du ^ 1];

        delete_unitig(v);
        for (uint8_t d = 0; d < 2; ++d) {
            auto old = unitigs[u].out[d];
            for (auto oe : old) remove_directed_edge(u, d, oe.to, oe.to_dir);
        }

        if (du == 0) {
            unitigs[u].seq = std::move(u_seq);
            unitigs[u].cov = new_cov;
            for (auto nb : v_out) {
                if (nb.to != v) add_directed_edge(u, 0, nb.to, nb.to_dir);
            }
            for (auto pb : u_back) {
                if (pb.to != v) add_directed_edge(u, 1, pb.to, pb.to_dir);
            }
        } else {
            unitigs[u].seq = revcomp_str(u_seq);
            unitigs[u].cov = new_cov;
            for (auto nb : v_out) {
                if (nb.to != v) add_directed_edge(u, 1, nb.to, nb.to_dir);
            }
            for (auto pb : u_back) {
                if (pb.to != v) add_directed_edge(u, 0, pb.to, pb.to_dir);
            }
        }
        return true;
    }

    // Bridge strict 1-to-1 high-complexity dead-end overlaps (min_ovl .. k-2 bp) on shallow strata
    size_t bridge_dead_end_overlaps(int min_ovl = 17) {
        if (k - 2 < min_ovl) return 0;
        auto high_complexity = [](std::string_view sv) -> bool {
            int cnt[4] = {0, 0, 0, 0};
            int non_per2 = 0;
            for (size_t i = 0; i < sv.size(); ++i) {
                cnt[encode_base(sv[i]) & 3]++;
                if (i >= 2 && sv[i] != sv[i - 2]) non_per2++;
            }
            int distinct = (cnt[0] > 0) + (cnt[1] > 0) + (cnt[2] > 0) + (cnt[3] > 0);
            int max_c = std::max({cnt[0], cnt[1], cnt[2], cnt[3]});
            return distinct >= 3 && max_c <= (int)sv.size() - 4 && non_per2 * 2 >= (int)sv.size();
        };

        size_t bridged = 0;
        for (int ovl = k - 2; ovl >= min_ovl; --ovl) {
            // Map ovl-bp prefix -> unique incoming dead-end state ((v << 1) | dv), or ~0U if ambiguous
            std::unordered_map<uint64_t, uint32_t> pref_map;
            std::unordered_map<uint64_t, uint32_t> suff_map;
            pref_map.reserve(unitigs.size() + 64);
            suff_map.reserve(unitigs.size() + 64);

            auto pack_ovl = [&](std::string_view sv) -> uint64_t {
                uint64_t x = 0;
                for (char c : sv) x = (x << 2) | (encode_base(c) & 3ULL);
                return x;
            };

            for (uint32_t u = 0; u < unitigs.size(); ++u) {
                if (!unitigs[u].alive || unitigs[u].circular) continue;
                if ((int)unitigs[u].seq.size() <= ovl + 4 || unitigs[u].cov > 25.0) continue;
                for (uint8_t d = 0; d < 2; ++d) {
                    std::string s = get_seq(u, d);
                    if (unitigs[u].out[d ^ 1].empty()) {
                        std::string_view pv(s.data(), ovl);
                        if (high_complexity(pv)) {
                            uint64_t key = pack_ovl(pv);
                            auto it = pref_map.find(key);
                            if (it == pref_map.end()) pref_map[key] = (u << 1) | d;
                            else it->second = ~0U;
                        }
                    }
                    if (unitigs[u].out[d].empty()) {
                        std::string_view sv(s.data() + s.size() - ovl, ovl);
                        if (high_complexity(sv)) {
                            uint64_t key = pack_ovl(sv);
                            auto it = suff_map.find(key);
                            if (it == suff_map.end()) suff_map[key] = (u << 1) | d;
                            else it->second = ~0U;
                        }
                    }
                }
            }

            size_t step_bridged = 0;
            for (const auto& [key, u_state] : suff_map) {
                if (u_state == ~0U) continue;
                auto it = pref_map.find(key);
                if (it == pref_map.end() || it->second == ~0U) continue;
                uint32_t u = u_state >> 1;
                uint8_t du = static_cast<uint8_t>(u_state & 1U);
                uint32_t v = it->second >> 1;
                uint8_t dv = static_cast<uint8_t>(it->second & 1U);
                if (u == v || !unitigs[u].alive || !unitigs[v].alive) continue;
                double cu = unitigs[u].cov, cv = unitigs[v].cov;
                if (std::min(cu, cv) < 0.22 * std::max(cu, cv)) continue;
                if (merge_dead_end_pair(u, du, v, dv, ovl)) {
                    step_bridged++;
                }
            }
            if (step_bridged > 0) {
                bridged += step_bridged;
                compact_chains();
            }
        }
        return bridged;
    }

    // Abundance-aware dead-end tip clipping
    size_t clip_tips(int max_tip_len) {
        size_t clipped = 0;
        bool changed = true;
        while (changed) {
            changed = false;
            for (uint32_t u = 0; u < unitigs.size(); ++u) {
                if (!unitigs[u].alive || unitigs[u].circular) continue;
                int ulen = static_cast<int>(unitigs[u].seq.size());
                if (ulen > max_tip_len) continue;

                // Isolated tiny singleton fragment
                if (unitigs[u].out[0].empty() && unitigs[u].out[1].empty()) {
                    if (ulen <= k + 4 && unitigs[u].cov <= 1.2) {
                        delete_unitig(u);
                        clipped++;
                    }
                    continue;
                }

                // Dead-end at one side, connected at the other side
                for (uint8_t dead_dir = 0; dead_dir < 2; ++dead_dir) {
                    if (!unitigs[u].alive) break;
                    if (!unitigs[u].out[dead_dir].empty()) continue;
                    uint8_t back_dir = dead_dir ^ 1;
                    if (unitigs[u].out[back_dir].size() != 1) continue;

                    UnitigEdge pe = unitigs[u].out[back_dir][0];
                    uint32_t p = pe.to;
                    uint8_t dp_in = pe.to_dir;
                    uint8_t dp_out = dp_in ^ 1; // direction from p toward u and its sibling branches
                    if (p == u || unitigs[p].out[dp_out].size() < 2) continue;

                    double best_alt_cov = 0.0;
                    int best_alt_len = 0;
                    for (auto sib : unitigs[p].out[dp_out]) {
                        if (sib.to == u) continue;
                        best_alt_cov = std::max(best_alt_cov, unitigs[sib.to].cov);
                        best_alt_len = std::max(best_alt_len, (int)unitigs[sib.to].seq.size());
                    }

                    // Conservative abundance-relative tip criterion (never amputates minor-strain or homologous species flanks!)
                    bool is_err_tip = (unitigs[u].cov <= 1.2 && best_alt_cov >= 3.0 && best_alt_len >= 2 * k) ||
                                      ((unitigs[u].cov <= 3.5 || unitigs[u].cov * 10.0 <= best_alt_cov) &&
                                       unitigs[u].cov * 4.5 <= best_alt_cov && best_alt_len >= 2 * k) ||
                                      (ulen <= k + 3 && unitigs[u].cov <= 4.0 &&
                                       unitigs[u].cov * 2.5 <= best_alt_cov && best_alt_len >= 2 * k);
                    if (is_err_tip) {
                        delete_unitig(u);
                        clipped++;
                        changed = true;
                        break;
                    }
                }
            }
            if (changed) compact_chains();
        }
        return clipped;
    }

    // Remove low-coverage non-local chimeric cross-links (H-bridges) between continuing unitigs
    size_t remove_chimeric_links() {
        size_t removed = 0;
        for (uint32_t u = 0; u < unitigs.size(); ++u) {
            if (!unitigs[u].alive || unitigs[u].circular) continue;
            if ((int)unitigs[u].seq.size() > 2 * k + 40 || unitigs[u].cov > 4.0) continue;
            if (unitigs[u].out[0].size() != 1 || unitigs[u].out[1].size() != 1) continue;

            auto e0 = unitigs[u].out[0][0];
            auto e1 = unitigs[u].out[1][0];
            if (e0.to == u || e1.to == u || e0.to == e1.to) continue;

            // Check if u is part of a local bubble (1- or 2-hop alternative path from (e1.to, e1.to_dir^1) to (e0.to, e0.to_dir))
            bool is_local_bubble = false;
            double alt0 = 0.0, alt1 = 0.0;
            int alt0_len = 0, alt1_len = 0;
            for (auto s : unitigs[e0.to].out[e0.to_dir ^ 1]) {
                if (s.to != u && unitigs[s.to].alive) {
                    alt0 = std::max(alt0, unitigs[s.to].cov);
                    alt0_len = std::max(alt0_len, (int)unitigs[s.to].seq.size());
                }
            }
            for (auto s : unitigs[e1.to].out[e1.to_dir ^ 1]) {
                if (s.to != u && unitigs[s.to].alive) {
                    alt1 = std::max(alt1, unitigs[s.to].cov);
                    alt1_len = std::max(alt1_len, (int)unitigs[s.to].seq.size());
                    if (s.to == e0.to && s.to_dir == e0.to_dir) is_local_bubble = true;
                    for (auto s2 : unitigs[s.to].out[s.to_dir]) {
                        if (s2.to == e0.to && s2.to_dir == e0.to_dir) is_local_bubble = true;
                    }
                }
            }
            if (is_local_bubble || alt0_len < 2 * k || alt1_len < 2 * k) continue;

            bool is_chimera =
                (unitigs[u].cov <= 1.25 && alt0 >= 4.0 && alt1 >= 4.0) ||
                (alt0 >= 25.0 && alt1 >= 25.0 && unitigs[u].cov <= 2.25 && unitigs[u].cov < 0.05 * std::min(alt0, alt1));
            if (is_chimera) {
                delete_unitig(u);
                removed++;
            }
        }
        if (removed > 0) compact_chains();
        return removed;
    }

    // Abundance-aware strain-safe simple bubble popping
    size_t pop_bubbles(bool final_pass) {
        (void)final_pass;
        size_t popped = 0;
        bool changed = true;
        int max_bub_len = 2 * k + 64;
        while (changed) {
            changed = false;
            for (uint32_t p = 0; p < unitigs.size(); ++p) {
                if (!unitigs[p].alive || unitigs[p].circular) continue;
                for (uint8_t dp = 0; dp < 2; ++dp) {
                    if (unitigs[p].out[dp].size() != 2) continue;
                    auto e1 = unitigs[p].out[dp][0];
                    auto e2 = unitigs[p].out[dp][1];
                    uint32_t b1 = e1.to, b2 = e2.to;
                    uint8_t d1 = e1.to_dir, d2 = e2.to_dir;
                    if (b1 == b2 || b1 == p || b2 == p) continue;
                    if (!unitigs[b1].alive || !unitigs[b2].alive) continue;
                    if ((int)unitigs[b1].seq.size() > max_bub_len || (int)unitigs[b2].seq.size() > max_bub_len) continue;
                    if (unitigs[b1].out[d1 ^ 1].size() != 1 || unitigs[b2].out[d2 ^ 1].size() != 1) continue;
                    if (unitigs[b1].out[d1].size() != 1 || unitigs[b2].out[d2].size() != 1) continue;

                    auto s1 = unitigs[b1].out[d1][0];
                    auto s2 = unitigs[b2].out[d2][0];
                    if (s1.to != s2.to || s1.to_dir != s2.to_dir) continue;
                    if (s1.to == p || s1.to == b1 || s1.to == b2) continue;

                    // Ensure b1 is higher coverage
                    if (unitigs[b2].cov > unitigs[b1].cov) {
                        std::swap(b1, b2);
                        std::swap(d1, d2);
                    }

                    std::string seq1 = get_seq(b1, d1);
                    std::string seq2 = get_seq(b2, d2);
                    int diff = std::abs((int)seq1.size() - (int)seq2.size());
                    int mm = diff;
                    if (seq1.size() == seq2.size()) {
                        mm = 0;
                        for (size_t i = 0; i < seq1.size(); ++i) if (seq1[i] != seq2[i]) mm++;
                    } else {
                        // Quick prefix+suffix match check for 1-2bp indel bubble
                        size_t lp = 0, ls = 0;
                        size_t min_l = std::min(seq1.size(), seq2.size());
                        while (lp < min_l && seq1[lp] == seq2[lp]) lp++;
                        while (ls < min_l - lp && seq1[seq1.size() - 1 - ls] == seq2[seq2.size() - 1 - ls]) ls++;
                        mm = static_cast<int>( std::max(seq1.size(), seq2.size()) - (lp + ls) );
                    }

                    double ratio = unitigs[b2].cov / std::max(0.1, unitigs[b1].cov);
                    bool should_pop = (ratio <= 0.22 && (unitigs[b2].cov <= 3.5 || ratio <= 0.09) &&
                                       mm <= std::max(2, k / 20));

                    if (should_pop) {
                        unitigs[b1].cov += unitigs[b2].cov;
                        delete_unitig(b2);
                        popped++;
                        changed = true;
                        break;
                    }
                }
            }
            if (changed) compact_chains();
        }
        return popped;
    }
};

template <size_t NW>
void extract_bidirected_unitigs(ShardedKmerIndex<NW>& idx, int k, BidirectedGraph& g) {
    g.k = k;
    g.unitigs.clear();
    auto& nodes = idx.nodes;
    size_t N = nodes.size();
    if (N == 0) return;

    auto out_mask = [&](uint32_t u, uint8_t d) -> uint8_t {
        return (d == 0) ? (nodes[u].adj & 0xF) : ((nodes[u].adj >> 4) & 0xF);
    };
    auto in_deg = [&](uint32_t u, uint8_t d) -> int {
        return __builtin_popcount(out_mask(u, d ^ 1));
    };
    auto single_bit = [](uint8_t m) -> uint8_t {
        return static_cast<uint8_t>(__builtin_ctz(m));
    };

    // Fast O(1) unitig step using precomputed uniq_next[d]!
    auto can_extend_fwd = [&](uint32_t u, uint8_t d, uint32_t& nxt_u, uint8_t& nxt_d, uint8_t& nxt_b) -> bool {
        uint32_t un = nodes[u].uniq_next[d];
        if (un == ~0U) return false;
        uint32_t v = un >> 1;
        uint8_t dv = static_cast<uint8_t>(un & 1U);
        if (v == u || in_deg(v, dv) != 1) return false;
        nxt_u = v;
        nxt_d = dv;
        nxt_b = single_bit(out_mask(u, d));
        return true;
    };

    // Is (u, d) the 5' start of a non-circular maximal unitig?
    // Yes iff we CANNOT extend backward from (u, d) [i.e., extend forward from (u, d^1)]!
    auto is_unitig_start = [&](uint32_t u, uint8_t d) -> bool {
        uint32_t pu; uint8_t pd, pb;
        return !can_extend_fwd(u, d ^ 1, pu, pd, pb);
    };

    struct RawChain {
        std::vector<std::pair<uint32_t, uint8_t>> states;
        std::string seq;
        double cov = 1.0;
        bool circular = false;
    };
    std::vector<RawChain> chains;
    chains.reserve(N / 16 + 64);

    // Pass 1: All linear unitigs starting from unitig starts
    for (uint32_t u = 0; u < N; ++u) {
        if (nodes[u].visited) continue;
        for (uint8_t d0 = 0; d0 < 2; ++d0) {
            if (nodes[u].visited) break;
            if (!is_unitig_start(u, d0)) continue;

            RawChain ch;
            uint32_t cur_u = u;
            uint8_t cur_d = d0;
            KmerWord<NW> start_km = (cur_d == 0) ? nodes[cur_u].kmer : nodes[cur_u].kmer.revcomp(k);
            ch.seq = start_km.to_string(k);
            uint64_t cov_sum = 0;

            while (true) {
                nodes[cur_u].visited = 1;
                ch.states.push_back({cur_u, cur_d});
                cov_sum += nodes[cur_u].count;
                uint32_t nu; uint8_t nd, nb;
                if (!can_extend_fwd(cur_u, cur_d, nu, nd, nb)) break;
                if (nodes[nu].visited) break;
                ch.seq.push_back(BIT2_TO_BASE[nb]);
                cur_u = nu;
                cur_d = nd;
            }
            ch.cov = double(cov_sum) / double(ch.states.size());
            chains.push_back(std::move(ch));
            break;
        }
    }

    // Pass 2: Any remaining unvisited k-mers belong to pure isolated cycles (in_deg == 1 && out_deg == 1 everywhere)
    for (uint32_t u = 0; u < N; ++u) {
        if (nodes[u].visited) continue;
        RawChain ch;
        ch.circular = true;
        uint32_t cur_u = u;
        uint8_t cur_d = 0;
        KmerWord<NW> start_km = nodes[cur_u].kmer;
        ch.seq = start_km.to_string(k);
        uint64_t cov_sum = 0;

        while (true) {
            nodes[cur_u].visited = 1;
            ch.states.push_back({cur_u, cur_d});
            cov_sum += nodes[cur_u].count;
            uint32_t nu; uint8_t nd, nb;
            if (!can_extend_fwd(cur_u, cur_d, nu, nd, nb)) break;
            if (nu == u && nd == 0) {
                // Completed circle cleanly without repeating the first (k-1) bases!
                // Wait: ch.seq currently has (k + num_steps) bases where num_steps = states.size() - 1;
                // Adding the closing edge adds 1 more base, making total unique circle length = states.size()!
                // Actually for linear alignment of circular plasmid/chromosome, states.size() bases (no k-1 wraparound)
                // avoids terminal self-duplication! Let's trim to exact cycle period = states.size() if states.size() >= k!
                break;
            }
            if (nodes[nu].visited) break;
            ch.seq.push_back(BIT2_TO_BASE[nb]);
            cur_u = nu;
            cur_d = nd;
        }
        if (ch.circular && (int)ch.states.size() >= k && ch.seq.size() > ch.states.size()) {
            ch.seq.resize(ch.states.size());
        }
        ch.cov = double(cov_sum) / double(ch.states.size());
        chains.push_back(std::move(ch));
    }

    // Map terminal k-mer states to unitig IDs & orientations to wire bidirected edges!
    // Start of forward unitig i is chains[i].states.front() -> enters (i, 0).
    // Start of RC unitig i is (chains[i].states.back().first, chains[i].states.back().second ^ 1) -> enters (i, 1).
    // Flat open-addressed table mapping start state ((kmer_id<<1)|dir) -> ((unitig_id<<1)|udir)
    struct StartSlot { uint64_t key = ~0ULL; uint64_t val = ~0ULL; };
    size_t sm_cap = 64;
    while (sm_cap < chains.size() * 4 + 64) sm_cap <<= 1;
    std::vector<StartSlot> start_tab(sm_cap);
    size_t sm_mask = sm_cap - 1;
    auto sm_put = [&](uint64_t key, uint64_t val) {
        size_t sl = splitmix64(key) & sm_mask;
        while (start_tab[sl].key != ~0ULL) {
            if (start_tab[sl].key == key) { start_tab[sl].val = val; return; }
            sl = (sl + 1) & sm_mask;
        }
        start_tab[sl] = {key, val};
    };
    auto sm_get = [&](uint64_t key) -> uint64_t {
        size_t sl = splitmix64(key) & sm_mask;
        while (start_tab[sl].key != ~0ULL) {
            if (start_tab[sl].key == key) return start_tab[sl].val;
            sl = (sl + 1) & sm_mask;
        }
        return ~0ULL;
    };

    g.unitigs.resize(chains.size());
    for (uint32_t uid = 0; uid < chains.size(); ++uid) {
        g.unitigs[uid].seq = std::move(chains[uid].seq);
        g.unitigs[uid].cov = chains[uid].cov;
        g.unitigs[uid].circular = chains[uid].circular;
        g.unitigs[uid].alive = true;
        if (!chains[uid].circular) {
            auto [fu, fd] = chains[uid].states.front();
            sm_put((uint64_t(fu) << 1) | fd, (uint64_t(uid) << 1) | 0ULL);

            auto [bu, bd] = chains[uid].states.back();
            sm_put((uint64_t(bu) << 1) | (bd ^ 1), (uint64_t(uid) << 1) | 1ULL);
        }
    }

    // Wire all outgoing edges from 3' end of (uid, 0) and 3' end of (uid, 1)
    for (uint32_t uid = 0; uid < chains.size(); ++uid) {
        if (chains[uid].circular) continue;
        {
            auto [bu, bd] = chains[uid].states.back();
            uint8_t om = out_mask(bu, bd);
            for (uint8_t b = 0; b < 4; ++b) {
                if (om & (1U << b)) {
                    auto [nu, nd] = idx.step_forward(bu, bd, b, k);
                    if (nu != ~0U) {
                        uint64_t v = sm_get((uint64_t(nu) << 1) | nd);
                        if (v != ~0ULL) {
                            g.add_directed_edge(uid, 0, static_cast<uint32_t>(v >> 1), static_cast<uint8_t>(v & 1ULL));
                        }
                    }
                }
            }
        }
        {
            auto [fu, fd] = chains[uid].states.front();
            uint8_t rfd = fd ^ 1;
            uint8_t om = out_mask(fu, rfd);
            for (uint8_t b = 0; b < 4; ++b) {
                if (om & (1U << b)) {
                    auto [nu, nd] = idx.step_forward(fu, rfd, b, k);
                    if (nu != ~0U) {
                        uint64_t v = sm_get((uint64_t(nu) << 1) | nd);
                        if (v != ~0ULL) {
                            g.add_directed_edge(uid, 1, static_cast<uint32_t>(v >> 1), static_cast<uint8_t>(v & 1ULL));
                        }
                    }
                }
            }
        }
    }
}

template <size_t NW>
std::vector<Contig> run_dbg_iteration(
    const PackedReadStore& reads,
    const std::vector<Contig>& prev_contigs,
    int k,
    bool rescue_mercy,
    bool is_final_k,
    int threads,
    BidirectedGraph* out_final_graph = nullptr)
{
    ShardedKmerIndex<NW> idx;
    idx.build_from_reads_and_contigs(reads, prev_contigs, k, rescue_mercy, threads);

    auto t_ext = std::chrono::steady_clock::now();
    BidirectedGraph g;
    extract_bidirected_unitigs(idx, k, g);
    // Free k-mer index RAM immediately!
    idx.nodes.clear();
    idx.nodes.shrink_to_fit();

    auto print_gstats = [&](const char* tag) {
        size_t alive = 0, ge500 = 0, tot_bp = 0, ge500_bp = 0, max_l = 0;
        for (const auto& u : g.unitigs) {
            if (!u.alive) continue;
            alive++;
            tot_bp += u.seq.size();
            max_l = std::max(max_l, u.seq.size());
            if (u.seq.size() >= 500) { ge500++; ge500_bp += u.seq.size(); }
        }
        std::cerr << "  [" << tag << " k=" << k << " +" << std::fixed << std::setprecision(2)
                  << elapsed_sec(t_ext) << "s] unitigs=" << alive << " tot_bp=" << tot_bp
                  << " ge500=" << ge500 << " (" << ge500_bp << " bp) max=" << max_l << "\n";
    };
    print_gstats("raw_extract");

    g.compact_chains();
    int tip_limit = prev_contigs.empty() ? (2 * k) : (k + 12);
    for (int pass = 0; pass < 3; ++pass) {
        size_t c1 = g.clip_tips(tip_limit);
        size_t c2 = g.remove_chimeric_links();
        size_t c3 = g.pop_bubbles(is_final_k);
        if (c1 + c2 + c3 == 0) break;
    }
    print_gstats("simplified");

    if (out_final_graph) {
        *out_final_graph = std::move(g);
        return {};
    }

    std::vector<Contig> out;
    out.reserve(g.unitigs.size());
    for (auto& u : g.unitigs) {
        if (!u.alive || u.seq.empty()) continue;
        out.push_back({std::move(u.seq), u.cov, u.circular});
    }
    return out;
}

// Conservative Paired-End Repeat Disentangling & Dead-End Overlap Stitching on Final BidirectedGraph!
void resolve_repeats_with_pairs(
    BidirectedGraph& g,
    const PackedReadStore& paired_reads, // even = R1 (or merged super-read), odd = R2 (or empty if merged)
    int threads)
{
    if (paired_reads.size() < 2 || g.unitigs.empty()) return;
    auto t0 = std::chrono::steady_clock::now();

    // Index unique 31-mers near the ends (first 750 bp and last 750 bp) of alive unitigs >= 90 bp
    const int KA = 31;
    struct Anchor {
        uint64_t hash;
        uint32_t uid;
        int32_t pos;  // 0-based position on forward unitig
        uint8_t dir;  // 0 if canonical == forward kmer on unitig, 1 if RC
    };
    std::vector<Anchor> anchors;
    for (uint32_t uid = 0; uid < g.unitigs.size(); ++uid) {
        if (!g.unitigs[uid].alive || g.unitigs[uid].circular) continue;
        const std::string& s = g.unitigs[uid].seq;
        int L = static_cast<int>(s.size());
        if (L < 90) continue;
        KmerWord<1> fwd{}, rev{};
        for (int i = 0; i < KA - 1; ++i) {
            uint8_t b = encode_base(s[i]) & 3;
            fwd.shift_left_add(b, KA);
            rev.shift_right_add(3 ^ b, KA);
        }
        for (int i = KA - 1; i < L; ++i) {
            uint8_t b = encode_base(s[i]) & 3;
            fwd.shift_left_add(b, KA);
            rev.shift_right_add(3 ^ b, KA);
            int p = i - KA + 1;
            if ((p < 750 || p > L - 750) && ((p & 3) == 0)) {
                bool d0 = (fwd < rev);
                KmerWord<1> canon = d0 ? fwd : rev;
                anchors.push_back({canon.hash(), uid, p, static_cast<uint8_t>(d0 ? 0 : 1)});
            }
        }
    }
    if (anchors.empty()) return;

    std::sort(anchors.begin(), anchors.end(), [](const Anchor& a, const Anchor& b) {
        return a.hash < b.hash;
    });

    // Keep ONLY strictly unique anchors (occurring once across all unitigs!)
    size_t cap = 1024;
    while (cap < anchors.size() * 2) cap <<= 1;
    struct Slot { uint64_t hash = ~0ULL; uint32_t idx = ~0U; };
    std::vector<Slot> table(cap);
    size_t mask = cap - 1;
    size_t i = 0;
    while (i < anchors.size()) {
        size_t j = i + 1;
        while (j < anchors.size() && anchors[j].hash == anchors[i].hash) j++;
        if (j - i == 1) {
            size_t sl = anchors[i].hash & mask;
            while (table[sl].idx != ~0U) sl = (sl + 1) & mask;
            table[sl] = {anchors[i].hash, static_cast<uint32_t>(i)};
        }
        i = j;
    }

    auto map_subread_exact = [&](size_t rid, uint32_t sub_start, uint32_t sub_len,
                                 uint32_t& out_uid, uint8_t& out_dir, int32_t& out_pos) -> bool {
        if ((int)sub_len < KA || sub_start + sub_len > paired_reads.lengths[rid]) return false;
        KmerWord<1> fwd{}, rev{};
        for (int p = 0; p < KA - 1; ++p) {
            uint8_t b = paired_reads.get_base(rid, sub_start + p);
            fwd.shift_left_add(b, KA);
            rev.shift_right_add(3 ^ b, KA);
        }
        uint32_t hit_uid = ~0U;
        uint8_t hit_dir = 0;
        int32_t hit_pos = 0;
        int hits = 0;
        for (uint32_t p = KA - 1; p < sub_len; ++p) {
            uint8_t b = paired_reads.get_base(rid, sub_start + p);
            fwd.shift_left_add(b, KA);
            rev.shift_right_add(3 ^ b, KA);
            bool d0 = (fwd < rev);
            uint64_t h = (d0 ? fwd : rev).hash();
            size_t sl = h & mask;
            while (table[sl].idx != ~0U) {
                if (table[sl].hash == h) {
                    const auto& anc = anchors[table[sl].idx];
                    uint8_t rdir = (d0 ? 0 : 1) ^ anc.dir;
                    int32_t rpos = (rdir == 0) ? (anc.pos - int32_t(p - KA + 1))
                                               : (anc.pos + KA + int32_t(p - KA + 1) - int32_t(sub_len));
                    if (hits == 0) {
                        hit_uid = anc.uid; hit_dir = rdir; hit_pos = rpos; hits = 1;
                    } else if (anc.uid == hit_uid && rdir == hit_dir && std::abs(rpos - hit_pos) <= 4) {
                        out_uid = hit_uid; out_dir = hit_dir; out_pos = hit_pos;
                        return true;
                    } else if (anc.uid != hit_uid) {
                        return false;
                    }
                    break;
                }
                sl = (sl + 1) & mask;
            }
        }
        if (hits == 1) {
            out_uid = hit_uid; out_dir = hit_dir; out_pos = hit_pos;
            return true;
        }
        return false;
    };

    size_t num_pairs = paired_reads.size() / 2;
    std::vector<std::unordered_map<uint64_t, uint32_t>> tl_links(threads);
    std::vector<std::vector<int32_t>> tl_inserts(threads);

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        auto& lmap = tl_links[tid];
        auto& ins = tl_inserts[tid];
        lmap.reserve(4096);

        #pragma omp for schedule(static, 4096)
        for (size_t pid = 0; pid < num_pairs; ++pid) {
            size_t r1 = 2 * pid;
            size_t r2 = 2 * pid + 1;
            uint32_t raw_l1 = paired_reads.lengths[r1];
            uint32_t raw_l2 = paired_reads.lengths[r2];

            uint32_t u1, u2;
            uint8_t d1, d2;
            int32_t p1, p2;
            int len1 = 0, len2 = 0;

            if (raw_l2 >= (uint32_t)KA && raw_l1 >= (uint32_t)KA) {
                if (!map_subread_exact(r1, 0, raw_l1, u1, d1, p1)) continue;
                if (!map_subread_exact(r2, 0, raw_l2, u2, d2, p2)) continue;
                len1 = static_cast<int>(raw_l1);
                len2 = static_cast<int>(raw_l2);
            } else if (raw_l2 == 0 && raw_l1 >= 150) {
                // Merged overlapping super-read: treat 5' 75bp and 3' 75bp as virtual FR pair!
                uint32_t sub_l = 75;
                uint8_t td2_fwd = 0;
                if (!map_subread_exact(r1, 0, sub_l, u1, d1, p1)) continue;
                if (!map_subread_exact(r1, raw_l1 - sub_l, sub_l, u2, td2_fwd, p2)) continue;
                d2 = td2_fwd ^ 1;
                len1 = static_cast<int>(sub_l);
                len2 = static_cast<int>(sub_l);
            } else {
                continue;
            }

            int L1 = static_cast<int>(g.unitigs[u1].seq.size());
            int L2 = static_cast<int>(g.unitigs[u2].seq.size());

            if (u1 == u2) {
                if (d1 == 0 && d2 == 1 && p2 + len2 > p1 && ins.size() < 8192) {
                    int frag = (p2 + len2) - p1;
                    if (frag >= 80 && frag <= 1500) ins.push_back(frag);
                } else if (d1 == 1 && d2 == 0 && p1 + len1 > p2 && ins.size() < 8192) {
                    int frag = (p1 + len1) - p2;
                    if (frag >= 80 && frag <= 1500) ins.push_back(frag);
                }
                continue;
            }

            int dist1 = (d1 == 0) ? (L1 - p1) : (p1 + len1);
            uint8_t td2 = d2 ^ 1;
            int dist2 = (td2 == 0) ? (p2 + len2) : (L2 - p2);
            if (dist1 >= 0 && dist1 <= 800 && dist2 >= 0 && dist2 <= 800 && (dist1 + dist2) <= 950) {
                uint64_t state1 = (uint64_t(u1) << 1) | d1;
                uint64_t state2 = (uint64_t(u2) << 1) | td2;
                lmap[(state1 << 32) | state2]++;
                uint64_t rstate1 = (uint64_t(u2) << 1) | d2;
                uint64_t rstate2 = (uint64_t(u1) << 1) | (d1 ^ 1);
                lmap[(rstate1 << 32) | rstate2]++;
            }
        }
    }

    std::unordered_map<uint64_t, uint32_t> pe_links;
    pe_links.reserve(16384);
    std::vector<int32_t> all_ins;
    for (int t = 0; t < threads; ++t) {
        for (auto& kv : tl_links[t]) pe_links[kv.first] += kv.second;
        all_ins.insert(all_ins.end(), tl_inserts[t].begin(), tl_inserts[t].end());
    }

    int max_rep_len = 550;
    if (all_ins.size() >= 100) {
        std::sort(all_ins.begin(), all_ins.end());
        int p90 = all_ins[(all_ins.size() * 9) / 10];
        max_rep_len = std::clamp(p90 + 50, 350, 800);
    }

    auto get_pe = [&](uint32_t u1, uint8_t d1, uint32_t u2, uint8_t d2) -> uint32_t {
        uint64_t key = (((uint64_t(u1) << 1) | d1) << 32) | ((uint64_t(u2) << 1) | d2);
        auto it = pe_links.find(key);
        return (it == pe_links.end()) ? 0U : it->second;
    };

    // Step A: Resolve classic short repeat unitigs R where ALL incoming and outgoing branches pair 1-to-1!
    // Defer compact_chains() until after Step B so unitig IDs in pe_links remain invariant!
    size_t resolved = 0;
    uint32_t orig_n = static_cast<uint32_t>(g.unitigs.size());
    for (uint32_t r = 0; r < orig_n; ++r) {
        if (!g.unitigs[r].alive || g.unitigs[r].circular) continue;
        int rlen = static_cast<int>(g.unitigs[r].seq.size());
        if (rlen > max_rep_len) continue;
        size_t n_in = g.unitigs[r].out[1].size();
        size_t n_out = g.unitigs[r].out[0].size();
        if (n_in < 2 || n_out < 2 || n_in != n_out || n_in > 4) continue;

        std::vector<UnitigEdge> ins;
        bool ok_flanks = true;
        for (auto back_e : g.unitigs[r].out[1]) {
            if (back_e.to == r || (int)g.unitigs[back_e.to].seq.size() < 150) { ok_flanks = false; break; }
            ins.push_back({back_e.to, static_cast<uint8_t>(back_e.to_dir ^ 1)});
        }
        auto outs = g.unitigs[r].out[0];
        for (auto out_e : outs) {
            if (out_e.to == r || (int)g.unitigs[out_e.to].seq.size() < 150) { ok_flanks = false; break; }
        }
        if (!ok_flanks) continue;

        std::vector<int> match_out(n_in, -1);
        std::vector<int> used_out(n_out, 0);
        bool unambiguous = true;
        for (size_t ii = 0; ii < n_in; ++ii) {
            uint32_t best_c = 0, second_c = 0;
            int best_j = -1;
            for (size_t jj = 0; jj < n_out; ++jj) {
                uint32_t c = get_pe(ins[ii].to, ins[ii].to_dir, outs[jj].to, outs[jj].to_dir);
                if (c > best_c) { second_c = best_c; best_c = c; best_j = (int)jj; }
                else if (c > second_c) { second_c = c; }
            }
            if (best_j < 0 || best_c < 4 || second_c * 10 > best_c || used_out[best_j]) {
                unambiguous = false;
                break;
            }
            double cin = g.unitigs[ins[ii].to].cov;
            double cout = g.unitigs[outs[best_j].to].cov;
            if (cin < 0.40 * cout || cout < 0.40 * cin) {
                unambiguous = false;
                break;
            }
            if (g.unitigs[ins[ii].to].out[ins[ii].to_dir].size() != 1 ||
                g.unitigs[outs[best_j].to].out[outs[best_j].to_dir ^ 1].size() != 1) {
                unambiguous = false;
                break;
            }
            match_out[ii] = best_j;
            used_out[best_j] = 1;
        }
        if (!unambiguous) continue;

        std::string r_seq = g.unitigs[r].seq;
        g.delete_unitig(r);
        for (size_t ii = 0; ii < n_in; ++ii) {
            size_t jj = static_cast<size_t>(match_out[ii]);
            uint32_t clone_id = static_cast<uint32_t>(g.unitigs.size());
            double clone_cov = 0.5 * (g.unitigs[ins[ii].to].cov + g.unitigs[outs[jj].to].cov);
            g.unitigs.push_back({r_seq, clone_cov, true, false, {}});
            g.add_directed_edge(ins[ii].to, ins[ii].to_dir, clone_id, 0);
            g.add_directed_edge(clone_id, 0, outs[jj].to, outs[jj].to_dir);
        }
        resolved++;
    }

    // Step B: PE-verified Dead-End Overlap Stitcher (stitches shallow 8..k-1 bp overlaps supported by PE pairs!)
    struct BestPartner { uint32_t partner = ~0U; uint32_t best_c = 0; uint32_t second_c = 0; };
    std::vector<BestPartner> out_best(orig_n * 2), in_best(orig_n * 2);
    for (const auto& [key, cnt] : pe_links) {
        uint32_t st1 = static_cast<uint32_t>(key >> 32);
        uint32_t st2 = static_cast<uint32_t>(key & 0xFFFFFFFFULL);
        if (st1 >= orig_n * 2 || st2 >= orig_n * 2) continue;
        uint32_t u1 = st1 >> 1, u2 = st2 >> 1;
        if (!g.unitigs[u1].alive || !g.unitigs[u2].alive) continue;

        auto& ob = out_best[st1];
        if (cnt > ob.best_c) { ob.second_c = ob.best_c; ob.best_c = cnt; ob.partner = st2; }
        else if (cnt > ob.second_c) { ob.second_c = cnt; }

        auto& ib = in_best[st2];
        if (cnt > ib.best_c) { ib.second_c = ib.best_c; ib.best_c = cnt; ib.partner = st1; }
        else if (cnt > ib.second_c) { ib.second_c = cnt; }
    }

    size_t pe_stitched = 0;
    for (uint32_t st1 = 0; st1 < orig_n * 2; ++st1) {
        const auto& ob = out_best[st1];
        if (ob.partner == ~0U || ob.best_c < 2 || ob.second_c > 0) continue;
        uint32_t st2 = ob.partner;
        const auto& ib = in_best[st2];
        if (ib.partner != st1 || ib.second_c > 0) continue;

        uint32_t u = st1 >> 1, v = st2 >> 1;
        uint8_t du = static_cast<uint8_t>(st1 & 1U), dv = static_cast<uint8_t>(st2 & 1U);
        if (u == v || !g.unitigs[u].alive || !g.unitigs[v].alive) continue;
        if (g.unitigs[u].circular || g.unitigs[v].circular) continue;
        if (!g.unitigs[u].out[du].empty() || !g.unitigs[v].out[dv ^ 1].empty()) continue;

        double cu = g.unitigs[u].cov, cv = g.unitigs[v].cov;
        if (std::min(cu, cv) < 0.25 * std::max(cu, cv)) continue;

        std::string su = g.get_seq(u, du);
        std::string sv = g.get_seq(v, dv);
        int max_ovl = std::min({(int)su.size() - 4, (int)sv.size() - 4, g.k - 1});
        int min_ovl = 12;
        int found_ovl = -1;
        for (int ovl = max_ovl; ovl >= min_ovl; --ovl) {
            if (su.compare(su.size() - ovl, ovl, sv, 0, ovl) == 0) {
                if (ovl < 14) {
                    int cnt[4] = {0, 0, 0, 0};
                    for (int p = 0; p < ovl; ++p) cnt[encode_base(sv[p]) & 3]++;
                    int dist = (cnt[0] > 0) + (cnt[1] > 0) + (cnt[2] > 0) + (cnt[3] > 0);
                    if (dist < 3) continue;
                }
                found_ovl = ovl;
                break;
            }
        }
        if (found_ovl > 0 && g.merge_dead_end_pair(u, du, v, dv, found_ovl)) {
            pe_stitched++;
        }
    }

    if (resolved > 0 || pe_stitched > 0) g.compact_chains();
    std::cerr << "[StrataGraph-SR] PE resolution: resolved " << resolved
              << " repeats, stitched " << pe_stitched << " dead-end overlaps in "
              << std::fixed << std::setprecision(2) << elapsed_sec(t0) << "s\n";
}

// Junction (k-1)-mer overlap deduplication + final contig extraction!
// Eliminates redundant (k-1)-bp overlaps at unresolved branching junctions while preserving genome_fraction!
std::vector<Contig> extract_deduped_contigs(BidirectedGraph& g, int min_contig_len = 500) {
    int ovl = g.k - 1;
    uint32_t n = static_cast<uint32_t>(g.unitigs.size());

    // Priority order: longer contigs claim junction (k-1)-mers first!
    std::vector<uint32_t> order;
    order.reserve(n);
    for (uint32_t u = 0; u < n; ++u) {
        if (g.unitigs[u].alive && !g.unitigs[u].seq.empty()) order.push_back(u);
    }
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        if (g.unitigs[a].seq.size() != g.unitigs[b].seq.size())
            return g.unitigs[a].seq.size() > g.unitigs[b].seq.size();
        return g.unitigs[a].cov > g.unitigs[b].cov;
    });

    // Hash canonical (k-1)-mer at each junction end; once claimed by a >=500bp contig,
    // subsequent contigs touching that exact (k-1)-mer trim up to (k-1) bases from that end!
    std::unordered_set<std::string> claimed_junctions;
    claimed_junctions.reserve(order.size() * 2 + 16);

    auto canon_str = [](std::string_view sv) -> std::string {
        std::string f(sv);
        std::string r = revcomp_str(sv);
        return (f < r) ? f : r;
    };

    std::vector<Contig> out;
    out.reserve(order.size());

    for (uint32_t u : order) {
        auto& nd = g.unitigs[u];
        int L = static_cast<int>(nd.seq.size());
        if (L < min_contig_len) continue;
        if (nd.circular || ovl <= 0 || L <= ovl) {
            out.push_back({nd.seq, nd.cov, nd.circular});
            continue;
        }

        // Check 5' junction (out[1] non-empty) and 3' junction (out[0] non-empty)
        bool has_left_junc = !nd.out[1].empty();
        bool has_right_junc = !nd.out[0].empty();

        std::string left_key = has_left_junc ? canon_str(std::string_view(nd.seq).substr(0, ovl)) : "";
        std::string right_key = has_right_junc ? canon_str(std::string_view(nd.seq).substr(L - ovl, ovl)) : "";

        bool trim_left = has_left_junc && (claimed_junctions.count(left_key) > 0);
        bool trim_right = has_right_junc && (claimed_junctions.count(right_key) > 0);

        int unique_mid = L - (trim_left ? ovl : 0) - (trim_right ? ovl : 0);
        // If both ends were already claimed AND unique middle is tiny (< 80 bp), it's a pure junction bridge stub -> skip!
        if (trim_left && trim_right && unique_mid < 80) {
            continue;
        }

        int cut_l = 0, cut_r = 0;
        int budget = L - min_contig_len;
        if (trim_left && budget > 0) {
            cut_l = std::min(ovl, budget);
            budget -= cut_l;
        }
        if (trim_right && budget > 0) {
            cut_r = std::min(ovl, budget);
            budget -= cut_r;
        }

        if (has_left_junc && cut_l == 0) claimed_junctions.insert(left_key);
        if (has_right_junc && cut_r == 0) claimed_junctions.insert(right_key);

        out.push_back({nd.seq.substr(cut_l, L - cut_l - cut_r), nd.cov, false});
    }
    return out;
}

} // namespace

std::vector<Contig> assemble_short_reads(
    const std::vector<std::pair<std::filesystem::path, std::filesystem::path>>& paired_files,
    const std::vector<std::filesystem::path>& single_files,
    int threads)
{
    auto t_start = std::chrono::steady_clock::now();
    omp_set_num_threads(threads);

    PackedReadStore reads;
    reads.init(true, 2000000, 300000000ULL);
    uint64_t max_read_len = 0;
    uint64_t max_raw_len = 0;

    // Step 1: Parallel-pipelined paired FASTQ reading + overlap adapter trimming + error correction
    const size_t BATCH = 32768;
    for (const auto& [p1, p2] : paired_files) {
        FastxReader rdr1(p1);
        FastxReader rdr2(p2);
        std::vector<RawRead> b1(BATCH), b2(BATCH);

        while (true) {
            size_t n1 = 0, n2 = 0;
            // Read R1 and R2 concurrently on 2 I/O threads!
            std::thread t_io([&]() {
                n2 = rdr2.read_batch(b2, BATCH, 1ULL << 28);
            });
            n1 = rdr1.read_batch(b1, BATCH, 1ULL << 28);
            t_io.join();

            size_t n = std::min(n1, n2);
            if (n == 0) break;

            for (size_t i = 0; i < n; ++i) {
                max_raw_len = std::max<uint64_t>(max_raw_len, std::max(b1[i].seq.size(), b2[i].seq.size()));
            }

            // Preprocess pairs in parallel across all OpenMP threads!
            #pragma omp parallel for num_threads(threads) schedule(static, 256)
            for (size_t i = 0; i < n; ++i) {
                preprocess_pair(b1[i], b2[i]);
            }

            // Append valid non-N segments (or split at N) into PackedReadStore;
            // keep R1 and R2 at consecutive even/odd indices (2*pid, 2*pid+1) for PE resolution!
            std::vector<uint8_t> tmp_b(1024), tmp_q(1024);
            auto pack_one = [&](const RawRead& r) {
                uint32_t L = static_cast<uint32_t>(r.seq.size());
                if (L > tmp_b.size()) { tmp_b.resize(L); tmp_q.resize(L); }
                // Find longest N-free window
                uint32_t best_s = 0, best_l = 0, cur_s = 0;
                for (uint32_t i = 0; i <= L; ++i) {
                    uint8_t code = (i < L) ? encode_base(r.seq[i]) : 4;
                    if (code == 4) {
                        if (i - cur_s > best_l) { best_s = cur_s; best_l = i - cur_s; }
                        cur_s = i + 1;
                    }
                }
                if (best_l < 21) {
                    reads.append_read(nullptr, nullptr, 0);
                    return;
                }
                for (uint32_t i = 0; i < best_l; ++i) {
                    tmp_b[i] = encode_base(r.seq[best_s + i]) & 3;
                    char q = (best_s + i < r.qual.size()) ? r.qual[best_s + i] : 'I';
                    tmp_q[i] = (q >= 33 + 20) ? 1 : 0;
                }
                if (best_l > max_read_len) max_read_len = best_l;
                reads.append_read(tmp_b.data(), tmp_q.data(), best_l);
            };

            for (size_t i = 0; i < n; ++i) {
                pack_one(b1[i]);
                pack_one(b2[i]);
            }
        }
    }

    size_t paired_count = reads.size();

    // Any unpaired single files (if ever provided)
    for (const auto& sp : single_files) {
        FastxReader rdr(sp);
        std::vector<RawRead> b(BATCH);
        std::vector<uint8_t> tmp_b(1024), tmp_q(1024);
        while (true) {
            size_t n = rdr.read_batch(b, BATCH, 1ULL << 28);
            if (n == 0) break;
            for (size_t i = 0; i < n; ++i) {
                uint32_t L = static_cast<uint32_t>(b[i].seq.size());
                if (L < 31) continue;
                if (L > tmp_b.size()) { tmp_b.resize(L); tmp_q.resize(L); }
                uint32_t valid_l = 0;
                for (uint32_t p = 0; p < L; ++p) {
                    uint8_t c = encode_base(b[i].seq[p]);
                    if (c == 4) break;
                    tmp_b[valid_l] = c;
                    tmp_q[valid_l] = (p < b[i].qual.size() && b[i].qual[p] >= 33 + 20) ? 1 : 0;
                    valid_l++;
                }
                if (valid_l >= 31) {
                    if (valid_l > max_read_len) max_read_len = valid_l;
                    reads.append_read(tmp_b.data(), tmp_q.data(), valid_l);
                }
            }
        }
    }

    std::cerr << "[StrataGraph-SR] Loaded & error-corrected " << reads.size()
              << " reads (" << (reads.total_bases() / 1e6) << " Mbp, max_len=" << max_read_len
              << ") in " << std::fixed << std::setprecision(2) << elapsed_sec(t_start) << "s\n";

    if (reads.total_bases() == 0) return {};
    if (max_raw_len == 0) max_raw_len = max_read_len;

    // Choose adaptive odd multi-k schedule starting at k=21 up to min(115, max_raw_len - 36)
    int k_cap = std::clamp<int>(static_cast<int>(max_raw_len) - 36, 21, 119);
    if ((k_cap & 1) == 0) k_cap--;

    std::vector<int> k_list;
    for (int cand : {21, 33, 55, 81, 105}) {
        if (cand <= k_cap) k_list.push_back(cand);
    }
    if (k_list.empty()) k_list.push_back(21);
    else if (k_list.back() + 14 <= k_cap) k_list.push_back(k_cap);

    std::vector<Contig> cur_contigs;
    BidirectedGraph final_graph;

    for (size_t ki = 0; ki < k_list.size(); ++ki) {
        int k = k_list[ki];
        bool do_mercy = (ki <= 1);
        bool is_last = (ki + 1 == k_list.size());
        BidirectedGraph* fg_ptr = is_last ? &final_graph : nullptr;

        if (k <= 31) {
            cur_contigs = run_dbg_iteration<1>(reads, cur_contigs, k, do_mercy, is_last, threads, fg_ptr);
        } else if (k <= 63) {
            cur_contigs = run_dbg_iteration<2>(reads, cur_contigs, k, do_mercy, is_last, threads, fg_ptr);
        } else if (k <= 95) {
            cur_contigs = run_dbg_iteration<3>(reads, cur_contigs, k, do_mercy, is_last, threads, fg_ptr);
        } else {
            cur_contigs = run_dbg_iteration<4>(reads, cur_contigs, k, do_mercy, is_last, threads, fg_ptr);
        }
    }

    // Paired-end repeat disentangling on final_graph
    if (paired_count >= 2) {
        resolve_repeats_with_pairs(final_graph, reads, threads);
    }

    auto result = extract_deduped_contigs(final_graph, 500);
    std::cerr << "[StrataGraph-SR] Finished assembly: " << result.size()
              << " contigs (>=500bp) in " << std::fixed << std::setprecision(2) << elapsed_sec(t_start) << "s\n";
    return result;
}

} // namespace sg
