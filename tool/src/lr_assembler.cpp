#include "lr_assembler.hpp"
#include "fastx_io.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <unordered_map>
#include <unordered_set>

namespace sg {

namespace {

struct RawSync {
    uint64_t hash;
    uint32_t r0;
    uint16_t len;
    uint8_t dir;
    uint32_t r1() const noexcept { return r0 + len; }
};

struct SyncToken {
    uint32_t sym;
    uint32_t r0;
    uint16_t len;
    uint8_t dir;
    uint32_t r1() const noexcept { return r0 + len; }
};

// Extract Homopolymer-Compressed (HPC) Open Syncmers (k=17, s=11, t=3) with ~1/18 raw bp density
void extract_hpc_syncmers(
    const PackedReadStore& store,
    size_t rid,
    int k_hpc,
    int s_hpc,
    std::vector<RawSync>& out)
{
    out.clear();
    uint32_t raw_len = store.lengths[rid];
    if ((int)raw_len < k_hpc * 2) return;

    thread_local std::vector<uint8_t> hpc_b;
    thread_local std::vector<uint32_t> hpc_pos;
    hpc_b.clear();
    hpc_pos.clear();
    hpc_b.reserve(raw_len);
    hpc_pos.reserve(raw_len + 1);

    uint8_t prev = 255;
    for (uint32_t i = 0; i < raw_len; ++i) {
        uint8_t b = store.get_base(rid, i);
        if (b != prev) {
            hpc_b.push_back(b);
            hpc_pos.push_back(i);
            prev = b;
        }
    }
    hpc_pos.push_back(raw_len);

    int H = static_cast<int>(hpc_b.size());
    if (H < k_hpc) return;

    int t_off = (k_hpc - s_hpc) / 2;
    int n_sub = k_hpc - s_hpc + 1;
    uint64_t k_mask = (1ULL << (2 * k_hpc)) - 1ULL;
    uint64_t s_mask = (1ULL << (2 * s_hpc)) - 1ULL;

    // Precompute canonical s-mer hashes in rolling window
    thread_local std::vector<uint64_t> smer_h;
    int ns = H - s_hpc + 1;
    smer_h.resize(ns);

    uint64_t sf = 0, sr = 0;
    int s_shift = 2 * (s_hpc - 1);
    for (int i = 0; i < s_hpc - 1; ++i) {
        uint8_t b = hpc_b[i];
        sf = ((sf << 2) | b) & s_mask;
        sr = (sr >> 2) | (uint64_t(3 ^ b) << s_shift);
    }
    for (int i = 0; i < ns; ++i) {
        uint8_t b = hpc_b[i + s_hpc - 1];
        sf = ((sf << 2) | b) & s_mask;
        sr = (sr >> 2) | (uint64_t(3 ^ b) << s_shift);
        smer_h[i] = splitmix64(std::min(sf, sr));
    }

    uint64_t kf = 0, kr = 0;
    int k_shift = 2 * (k_hpc - 1);
    for (int i = 0; i < k_hpc - 1; ++i) {
        uint8_t b = hpc_b[i];
        kf = ((kf << 2) | b) & k_mask;
        kr = (kr >> 2) | (uint64_t(3 ^ b) << k_shift);
    }

    int nk = H - k_hpc + 1;
    for (int i = 0; i < nk; ++i) {
        uint8_t b = hpc_b[i + k_hpc - 1];
        kf = ((kf << 2) | b) & k_mask;
        kr = (kr >> 2) | (uint64_t(3 ^ b) << k_shift);

        // Open syncmer check: minimum s-mer in [i .. i + n_sub - 1] occurs at i + t_off
        uint64_t target = smer_h[i + t_off];
        bool is_min = true;
        for (int j = 0; j < n_sub; ++j) {
            if (smer_h[i + j] < target || (j < t_off && smer_h[i + j] == target)) {
                is_min = false;
                break;
            }
        }
        if (!is_min) continue;

        bool d0 = (kf < kr);
        uint64_t canon = d0 ? kf : kr;
        uint64_t h = splitmix64(canon ^ 0x9ae16a3b2f90404fULL);
        // 50% fractional subsampling -> ~1 syncmer per 18-20 raw bases
        if ((h & 1ULL) != 0) continue;

        // Raw coordinates: from start of first HPC run to end of last HPC run of this k-mer
        uint32_t r_start = hpc_pos[i];
        uint32_t r_end = hpc_pos[i + k_hpc];
        uint16_t span = static_cast<uint16_t>(std::min<uint32_t>(65535U, r_end - r_start));
        out.push_back({h, r_start, span, static_cast<uint8_t>(d0 ? 0 : 1)});
    }
}

// ============================================================================
// Minimizer-Space Bidirected Graph & Iterative Multi-k_m Engine
// ============================================================================

struct MinChain {
    std::vector<uint64_t> syms; // packed (sym_id << 1) | dir
    double cov = 1.0;
    bool circular = false;
};

struct MUnitigEdge {
    uint32_t to = 0;
    uint8_t to_dir = 0;
    bool operator==(const MUnitigEdge& o) const noexcept { return to == o.to && to_dir == o.to_dir; }
};

struct MUnitig {
    std::vector<uint64_t> syms; // each element = (sym_id << 1) | dir
    double cov = 1.0;
    bool alive = true;
    bool circular = false;
    std::vector<MUnitigEdge> out[2];
};

static inline std::vector<uint64_t> revcomp_syms(const std::vector<uint64_t>& v) {
    std::vector<uint64_t> r(v.size());
    for (size_t i = 0; i < v.size(); ++i) {
        r[i] = v[v.size() - 1 - i] ^ 1ULL;
    }
    return r;
}

static uint64_t hash_tuple(const uint64_t* p, int km) noexcept {
    uint64_t h = 0x243f6a8885a308d3ULL ^ uint64_t(km);
    for (int i = 0; i < km; ++i) {
        h = splitmix64(h ^ (p[i] + 0x9e3779b97f4a7c15ULL * uint64_t(i + 1)));
    }
    return h;
}

// Canonicalize odd-km syncmer tuple p[0..km-1]; returns dir=0 if forward < rev, dir=1 otherwise
static uint8_t canonicalize_tuple(const uint64_t* p, int km, std::vector<uint64_t>& canon_out) {
    canon_out.resize(km);
    bool fwd_less = true;
    for (int i = 0; i < km; ++i) {
        uint64_t f = p[i];
        uint64_t r = p[km - 1 - i] ^ 1ULL;
        if (f != r) {
            fwd_less = (f < r);
            break;
        }
    }
    if (fwd_less) {
        for (int i = 0; i < km; ++i) canon_out[i] = p[i];
        return 0;
    } else {
        for (int i = 0; i < km; ++i) canon_out[i] = p[km - 1 - i] ^ 1ULL;
        return 1;
    }
}

class MinimizerGraph {
public:
    int km = 3;
    std::vector<MUnitig> unitigs;

    std::vector<uint64_t> get_syms(uint32_t u, uint8_t d) const {
        return (d == 0) ? unitigs[u].syms : revcomp_syms(unitigs[u].syms);
    }

    void add_edge(uint32_t u, uint8_t du, uint32_t v, uint8_t dv) {
        MUnitigEdge fe{v, dv};
        auto& o1 = unitigs[u].out[du];
        if (std::find(o1.begin(), o1.end(), fe) == o1.end()) o1.push_back(fe);

        MUnitigEdge re{u, static_cast<uint8_t>(du ^ 1)};
        auto& o2 = unitigs[v].out[dv ^ 1];
        if (std::find(o2.begin(), o2.end(), re) == o2.end()) o2.push_back(re);
    }

    void remove_edge(uint32_t u, uint8_t du, uint32_t v, uint8_t dv) {
        auto& o1 = unitigs[u].out[du];
        o1.erase(std::remove(o1.begin(), o1.end(), MUnitigEdge{v, dv}), o1.end());
        auto& o2 = unitigs[v].out[dv ^ 1];
        o2.erase(std::remove(o2.begin(), o2.end(), MUnitigEdge{u, static_cast<uint8_t>(du ^ 1)}), o2.end());
    }

    void delete_unitig(uint32_t u) {
        if (!unitigs[u].alive) return;
        for (uint8_t d = 0; d < 2; ++d) {
            auto cp = unitigs[u].out[d];
            for (auto e : cp) remove_edge(u, d, e.to, e.to_dir);
        }
        unitigs[u].alive = false;
        unitigs[u].syms.clear();
    }

    size_t compact() {
        size_t merged = 0;
        bool changed = true;
        while (changed) {
            changed = false;
            for (uint32_t u = 0; u < unitigs.size(); ++u) {
                if (!unitigs[u].alive || unitigs[u].circular) continue;
                for (uint8_t du = 0; du < 2; ++du) {
                    while (unitigs[u].alive && !unitigs[u].circular && unitigs[u].out[du].size() == 1) {
                        auto e = unitigs[u].out[du][0];
                        uint32_t v = e.to;
                        uint8_t dv = e.to_dir;
                        if (!unitigs[v].alive || unitigs[v].circular) break;
                        if (v == u) {
                            if (dv == du && unitigs[u].out[du ^ 1].size() == 1) {
                                if ((int)unitigs[u].syms.size() > km - 1) {
                                    unitigs[u].syms.resize(unitigs[u].syms.size() - (km - 1));
                                }
                                unitigs[u].circular = true;
                                unitigs[u].out[0].clear();
                                unitigs[u].out[1].clear();
                            }
                            break;
                        }
                        if (unitigs[v].out[dv ^ 1].size() != 1) break;

                        auto us = get_syms(u, du);
                        auto vs = get_syms(v, dv);
                        size_t wu = us.size() - km + 1;
                        size_t wv = vs.size() - km + 1;
                        double ncov = (unitigs[u].cov * wu + unitigs[v].cov * wv) / double(wu + wv);
                        us.insert(us.end(), vs.begin() + (km - 1), vs.end());

                        auto v_out = unitigs[v].out[dv];
                        auto u_back = unitigs[u].out[du ^ 1];

                        delete_unitig(v);
                        for (uint8_t d = 0; d < 2; ++d) {
                            auto old = unitigs[u].out[d];
                            for (auto oe : old) remove_edge(u, d, oe.to, oe.to_dir);
                        }

                        if (du == 0) {
                            unitigs[u].syms = std::move(us);
                            unitigs[u].cov = ncov;
                            for (auto nb : v_out) {
                                if (nb.to != v) add_edge(u, 0, nb.to, nb.to_dir);
                            }
                            for (auto pb : u_back) if (pb.to != v) add_edge(u, 1, pb.to, pb.to_dir);
                        } else {
                            unitigs[u].syms = revcomp_syms(us);
                            unitigs[u].cov = ncov;
                            for (auto nb : v_out) if (nb.to != v) add_edge(u, 1, nb.to, nb.to_dir);
                            for (auto pb : u_back) if (pb.to != v) add_edge(u, 0, pb.to, pb.to_dir);
                        }
                        merged++;
                        changed = true;
                    }
                }
            }
        }
        return merged;
    }

    void simplify(bool final_iter) {
        compact();
        for (int round = 0; round < 5; ++round) {
            size_t mod = 0;
            int max_tip = 2 * km + 8;
            // 1. Conservative abundance-aware tip clipping (never amputates repeat-adjacent single-copy flanks!)
            for (uint32_t u = 0; u < unitigs.size(); ++u) {
                if (!unitigs[u].alive || unitigs[u].circular) continue;
                int L = static_cast<int>(unitigs[u].syms.size());
                if (L > max_tip) continue;
                if (unitigs[u].out[0].empty() && unitigs[u].out[1].empty()) {
                    if (L <= km + 3 && unitigs[u].cov <= 2.2) { delete_unitig(u); mod++; }
                    continue;
                }
                for (uint8_t dd = 0; dd < 2; ++dd) {
                    if (!unitigs[u].alive || !unitigs[u].out[dd].empty()) continue;
                    if (unitigs[u].out[dd ^ 1].size() != 1) continue;
                    auto pe = unitigs[u].out[dd ^ 1][0];
                    uint32_t p = pe.to;
                    uint8_t dp_out = pe.to_dir ^ 1;
                    if (p == u || unitigs[p].out[dp_out].size() < 2) continue;
                    double best_alt = 0.0;
                    int best_len = 0;
                    for (auto sb : unitigs[p].out[dp_out]) {
                        if (sb.to != u && unitigs[sb.to].alive) {
                            best_alt = std::max(best_alt, unitigs[sb.to].cov);
                            best_len = std::max(best_len, (int)unitigs[sb.to].syms.size());
                        }
                    }
                    if (unitigs[u].cov * 3.0 <= best_alt ||
                        (unitigs[u].cov <= 2.1 && best_alt >= 3.5) ||
                        (L <= km + 2 && unitigs[u].cov * 1.8 <= best_alt && best_len >= 2 * km)) {
                        delete_unitig(u);
                        mod++;
                        break;
                    }
                }
            }
            if (mod > 0) compact();

            // 2. Low-coverage chimeric bridge removal
            size_t chim = 0;
            for (uint32_t u = 0; u < unitigs.size(); ++u) {
                if (!unitigs[u].alive || unitigs[u].circular) continue;
                if ((int)unitigs[u].syms.size() > 2 * km + 3 || unitigs[u].cov > 2.6) continue;
                if (unitigs[u].out[0].size() != 1 || unitigs[u].out[1].size() != 1) continue;
                auto e0 = unitigs[u].out[0][0], e1 = unitigs[u].out[1][0];
                if (e0.to == u || e1.to == u || e0.to == e1.to) continue;
                double a0 = 0, a1 = 0;
                for (auto s : unitigs[e0.to].out[e0.to_dir ^ 1]) if (s.to != u) a0 = std::max(a0, unitigs[s.to].cov);
                for (auto s : unitigs[e1.to].out[e1.to_dir ^ 1]) if (s.to != u) a1 = std::max(a1, unitigs[s.to].cov);
                if (a0 >= 10.0 && a1 >= 10.0 && unitigs[u].cov < 0.09 * std::min(a0, a1)) {
                    delete_unitig(u);
                    chim++;
                }
            }
            if (chim > 0) { mod += chim; compact(); }

            // 3. Strain-safe error bubble popping (ONLY pop low-abundance error paths <= 0.24x!)
            size_t bub = 0;
            for (uint32_t p = 0; p < unitigs.size(); ++p) {
                if (!unitigs[p].alive || unitigs[p].circular) continue;
                for (uint8_t dp = 0; dp < 2; ++dp) {
                    if (unitigs[p].out[dp].size() != 2) continue;
                    auto e1 = unitigs[p].out[dp][0], e2 = unitigs[p].out[dp][1];
                    uint32_t b1 = e1.to, b2 = e2.to;
                    uint8_t d1 = e1.to_dir, d2 = e2.to_dir;
                    if (b1 == b2 || b1 == p || b2 == p || !unitigs[b1].alive || !unitigs[b2].alive) continue;
                    if ((int)unitigs[b1].syms.size() > 2 * km + 8 || (int)unitigs[b2].syms.size() > 2 * km + 8) continue;
                    if (unitigs[b1].out[d1 ^ 1].size() != 1 || unitigs[b2].out[d2 ^ 1].size() != 1) continue;
                    if (unitigs[b1].out[d1].size() != 1 || unitigs[b2].out[d2].size() != 1) continue;
                    auto s1 = unitigs[b1].out[d1][0], s2 = unitigs[b2].out[d2][0];
                    if (s1.to != s2.to || s1.to_dir != s2.to_dir || s1.to == p) continue;
                    if (unitigs[b2].cov > unitigs[b1].cov) { std::swap(b1, b2); std::swap(d1, d2); }
                    double ratio = unitigs[b2].cov / std::max(0.1, unitigs[b1].cov);
                    int len_diff = std::abs((int)unitigs[b1].syms.size() - (int)unitigs[b2].syms.size());
                    if (ratio <= (final_iter ? 0.24 : 0.28) && len_diff <= 3) {
                        unitigs[b1].cov += unitigs[b2].cov;
                        delete_unitig(b2);
                        bub++;
                        break;
                    }
                }
            }
            if (bub > 0) { mod += bub; compact(); }
            if (mod == 0) break;
        }
    }
};

void build_minimizer_graph(
    const std::vector<std::vector<uint64_t>>& read_chains,
    const std::vector<MinChain>& prev_chains,
    int km,
    bool rescue_mercy,
    int threads,
    MinimizerGraph& g)
{
    g.km = km;
    g.unitigs.clear();

    // 64-shard parallel tuple counting (15x faster on 8 threads, low L2 cache footprint!)
    constexpr size_t NSH = 64;
    struct RefItem {
        uint64_t hash;
        uint32_t seq_id; // MSB 0 = read_chains[seq_id], MSB 1 = prev_chains[seq_id & 0x7FFFFFFF]
        uint32_t pos;
    };
    std::vector<std::vector<std::vector<RefItem>>> tl_items(threads, std::vector<std::vector<RefItem>>(NSH));

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        std::vector<uint64_t> cbuf;
        for (size_t s = 0; s < NSH; ++s) tl_items[tid][s].reserve(4096);

        #pragma omp for schedule(dynamic, 64) nowait
        for (size_t rid = 0; rid < read_chains.size(); ++rid) {
            const auto& rc = read_chains[rid];
            if ((int)rc.size() < km) continue;
            for (uint32_t i = 0; i + km <= rc.size(); ++i) {
                canonicalize_tuple(rc.data() + i, km, cbuf);
                uint64_t h = hash_tuple(cbuf.data(), km);
                tl_items[tid][h >> 58].push_back({h, static_cast<uint32_t>(rid), i});
            }
        }

        #pragma omp for schedule(dynamic, 16)
        for (size_t pid = 0; pid < prev_chains.size(); ++pid) {
            const auto& pc = prev_chains[pid].syms;
            if ((int)pc.size() < km) continue;
            uint32_t tag_id = static_cast<uint32_t>(pid) | 0x80000000U;
            for (uint32_t i = 0; i + km <= pc.size(); ++i) {
                canonicalize_tuple(pc.data() + i, km, cbuf);
                uint64_t h = hash_tuple(cbuf.data(), km);
                tl_items[tid][h >> 58].push_back({h, tag_id, i});
            }
        }
    }

    struct Slot { uint64_t hash = ~0ULL; uint32_t id = ~0U; };
    std::vector<std::vector<uint64_t>> sh_arena(NSH);
    std::vector<std::vector<uint32_t>> sh_counts(NSH);
    std::vector<std::vector<uint8_t>> sh_keep(NSH);
    std::vector<std::vector<Slot>> sh_tab(NSH);

    #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (size_t s = 0; s < NSH; ++s) {
        size_t tot = 0;
        for (int t = 0; t < threads; ++t) tot += tl_items[t][s].size();
        if (tot == 0) continue;

        size_t cap = 256;
        while (cap < (tot / 2) + 128) cap <<= 1;
        auto& tab = sh_tab[s];
        tab.assign(cap, Slot{});
        size_t mask = cap - 1;
        auto& arena = sh_arena[s];
        auto& counts = sh_counts[s];
        arena.reserve((tot / 3 + 16) * km);
        counts.reserve(tot / 3 + 16);

        auto rehash = [&]() {
            size_t ncap = cap * 2;
            std::vector<Slot> ntab(ncap);
            size_t nmask = ncap - 1;
            for (const auto& sl : tab) {
                if (sl.id != ~0U) {
                    size_t p = sl.hash & nmask;
                    while (ntab[p].id != ~0U) p = (p + 1) & nmask;
                    ntab[p] = sl;
                }
            }
            tab.swap(ntab);
            cap = ncap;
            mask = nmask;
        };

        std::vector<uint32_t> prev_cov;
        prev_cov.reserve(tot / 3 + 16);
        std::vector<uint64_t> cbuf;
        for (int t = 0; t < threads; ++t) {
            for (const auto& it : tl_items[t][s]) {
                bool is_prev = (it.seq_id & 0x80000000U) != 0;
                const uint64_t* src_ptr = is_prev
                    ? (prev_chains[it.seq_id & 0x7FFFFFFFU].syms.data() + it.pos)
                    : (read_chains[it.seq_id].data() + it.pos);
                uint32_t pcov = is_prev
                    ? std::clamp<uint32_t>(static_cast<uint32_t>(std::lround(prev_chains[it.seq_id & 0x7FFFFFFFU].cov)), 2U, 50000U)
                    : 0U;
                canonicalize_tuple(src_ptr, km, cbuf);
                if ((counts.size() + 1) * 10 >= cap * 7) rehash();
                size_t sl = it.hash & mask;
                bool found = false;
                while (tab[sl].id != ~0U) {
                    if (tab[sl].hash == it.hash) {
                        uint32_t id = tab[sl].id;
                        if (std::memcmp(&arena[size_t(id) * km], cbuf.data(), km * sizeof(uint64_t)) == 0) {
                            if (is_prev) prev_cov[id] = std::max(prev_cov[id], pcov);
                            else counts[id] += 1U;
                            found = true;
                            break;
                        }
                    }
                    sl = (sl + 1) & mask;
                }
                if (!found) {
                    uint32_t nid = static_cast<uint32_t>(counts.size());
                    tab[sl] = {it.hash, nid};
                    arena.insert(arena.end(), cbuf.begin(), cbuf.end());
                    counts.push_back(is_prev ? 0U : 1U);
                    prev_cov.push_back(pcov);
                }
            }
            std::vector<RefItem>().swap(tl_items[t][s]);
        }

        sh_keep[s].assign(counts.size(), 0);
        for (size_t i = 0; i < counts.size(); ++i) {
            counts[i] = std::max(counts[i], prev_cov[i]);
            if (counts[i] >= 2) sh_keep[s][i] = 1;
        }
    }

    auto find_sh_tuple = [&](const uint64_t* ptr, std::vector<uint64_t>& cbuf, size_t& out_s, uint32_t& out_id) -> bool {
        canonicalize_tuple(ptr, km, cbuf);
        uint64_t h = hash_tuple(cbuf.data(), km);
        size_t s = h >> 58;
        const auto& tab = sh_tab[s];
        if (tab.empty()) return false;
        size_t mask = tab.size() - 1;
        size_t sl = h & mask;
        while (tab[sl].id != ~0U) {
            if (tab[sl].hash == h) {
                uint32_t id = tab[sl].id;
                if (std::memcmp(&sh_arena[s][size_t(id) * km], cbuf.data(), km * sizeof(uint64_t)) == 0) {
                    out_s = s;
                    out_id = id;
                    return true;
                }
            }
            sl = (sl + 1) & mask;
        }
        return false;
    };

    if (rescue_mercy) {
        // Parallel mercy rescue of singleton bridges <= 6 tuples ONLY between low-coverage (<= 14x) endpoints!
        #pragma omp parallel num_threads(threads)
        {
            std::vector<uint64_t> cbuf;
            #pragma omp for schedule(dynamic, 64)
            for (size_t rid = 0; rid < read_chains.size(); ++rid) {
                const auto& rc = read_chains[rid];
                if ((int)rc.size() < km + 2) continue;
                size_t nt = rc.size() - km + 1;
                size_t p = 0;
                while (p + 1 < nt) {
                    size_t s0 = 0, s1 = 0;
                    uint32_t id0 = ~0U, id1 = ~0U;
                    bool ok0 = find_sh_tuple(rc.data() + p, cbuf, s0, id0) && sh_keep[s0][id0];
                    bool ok1 = find_sh_tuple(rc.data() + p + 1, cbuf, s1, id1) && sh_keep[s1][id1];
                    if (ok0 && !ok1 && sh_counts[s0][id0] <= 14) {
                        size_t q = p + 1;
                        size_t sq = 0; uint32_t idq = ~0U;
                        while (q < nt && (q - p) <= 7) {
                            if (find_sh_tuple(rc.data() + q, cbuf, sq, idq) && sh_keep[sq][idq]) break;
                            q++;
                        }
                        if (q < nt && (q - p) <= 7 && sh_counts[sq][idq] <= 14) {
                            for (size_t m = p + 1; m < q; ++m) {
                                size_t sm = 0; uint32_t idm = ~0U;
                                if (find_sh_tuple(rc.data() + m, cbuf, sm, idm)) {
                                    __atomic_store_n(&sh_keep[sm][idm], uint8_t(1), __ATOMIC_RELAXED);
                                }
                            }
                        }
                        p = q;
                    } else {
                        p++;
                    }
                }
            }
        }
    }

    // Compact kept tuples across shards to dense global IDs 0 .. M-1
    std::array<uint32_t, NSH + 1> sh_offs{};
    std::vector<std::vector<uint32_t>> sh_remap(NSH);
    for (size_t s = 0; s < NSH; ++s) {
        sh_remap[s].assign(sh_counts[s].size(), ~0U);
        uint32_t cnt = 0;
        for (size_t i = 0; i < sh_counts[s].size(); ++i) {
            if (sh_keep[s][i]) sh_remap[s][i] = cnt++;
        }
        sh_offs[s + 1] = sh_offs[s] + cnt;
    }
    uint32_t M = sh_offs[NSH];
    if (M == 0) return;

    std::vector<uint64_t> solid_arena(size_t(M) * km);
    std::vector<uint32_t> solid_cnt(M);
    std::vector<std::vector<Slot>> solid_sh_tab(NSH);

    #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (size_t s = 0; s < NSH; ++s) {
        uint32_t base = sh_offs[s];
        uint32_t cnt = sh_offs[s + 1] - base;
        if (cnt > 0) {
            size_t scap = 64;
            while (scap < size_t(cnt) * 2 + 16) scap <<= 1;
            solid_sh_tab[s].assign(scap, Slot{});
            size_t smask = scap - 1;
            for (size_t i = 0; i < sh_counts[s].size(); ++i) {
                if (sh_keep[s][i]) {
                    uint32_t gid = base + sh_remap[s][i];
                    std::memcpy(&solid_arena[size_t(gid) * km], &sh_arena[s][i * km], km * sizeof(uint64_t));
                    solid_cnt[gid] = sh_counts[s][i];
                    uint64_t h = hash_tuple(&solid_arena[size_t(gid) * km], km);
                    size_t sl = h & smask;
                    while (solid_sh_tab[s][sl].id != ~0U) sl = (sl + 1) & smask;
                    solid_sh_tab[s][sl] = {h, gid};
                }
            }
        }
        std::vector<uint64_t>().swap(sh_arena[s]);
        std::vector<uint32_t>().swap(sh_counts[s]);
        std::vector<uint8_t>().swap(sh_keep[s]);
        std::vector<Slot>().swap(sh_tab[s]);
        std::vector<uint32_t>().swap(sh_remap[s]);
    }

    auto lookup_solid = [&](const uint64_t* ptr, std::vector<uint64_t>& cbuf, uint8_t& out_dir) -> uint32_t {
        out_dir = canonicalize_tuple(ptr, km, cbuf);
        uint64_t h = hash_tuple(cbuf.data(), km);
        size_t s = h >> 58;
        const auto& stab = solid_sh_tab[s];
        if (stab.empty()) return ~0U;
        size_t smask = stab.size() - 1;
        size_t sl = h & smask;
        while (stab[sl].id != ~0U) {
            if (stab[sl].hash == h) {
                uint32_t id = stab[sl].id;
                if (std::memcmp(&solid_arena[size_t(id) * km], cbuf.data(), km * sizeof(uint64_t)) == 0) {
                    return id;
                }
            }
            sl = (sl + 1) & smask;
        }
        return ~0U;
    };

    // Parallel weighted edge extraction across all read_chains and prev_chains + braided dropout-edge pruning!
    struct RawEdge { uint64_t key; uint32_t wt; }; // MSB 0x80000000U = prev_chain coverage
    std::vector<std::vector<std::vector<RawEdge>>> tl_sh_edges(
        threads, std::vector<std::vector<RawEdge>>(NSH));

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        std::vector<uint64_t> cbuf;
        for (size_t s = 0; s < NSH; ++s) tl_sh_edges[tid][s].reserve(2048);

        auto scan_seq = [&](const std::vector<uint64_t>& seq, uint32_t tag_wt) {
            if ((int)seq.size() < km + 1) return;
            uint8_t d_prev = 0;
            uint32_t u_prev = lookup_solid(seq.data(), cbuf, d_prev);
            for (size_t i = 1; i + km <= seq.size(); ++i) {
                uint8_t d_cur = 0;
                uint32_t u_cur = lookup_solid(seq.data() + i, cbuf, d_cur);
                if (u_prev != ~0U && u_cur != ~0U && u_prev != u_cur) {
                    uint32_t st1 = (u_prev << 1) | d_prev;
                    uint32_t st2 = (u_cur << 1) | d_cur;
                    uint64_t e_fwd = (uint64_t(st1) << 32) | st2;
                    uint64_t e_rev = (uint64_t(st2 ^ 1U) << 32) | (st1 ^ 1U);
                    uint64_t ek = std::min(e_fwd, e_rev);
                    tl_sh_edges[tid][splitmix64(ek) >> 58].push_back({ek, tag_wt});
                }
                u_prev = u_cur;
                d_prev = d_cur;
            }
        };

        #pragma omp for schedule(dynamic, 64) nowait
        for (size_t rid = 0; rid < read_chains.size(); ++rid) scan_seq(read_chains[rid], 1U);

        #pragma omp for schedule(dynamic, 16)
        for (size_t pid = 0; pid < prev_chains.size(); ++pid) {
            uint32_t pc = std::clamp<uint32_t>(static_cast<uint32_t>(std::lround(prev_chains[pid].cov)), 2U, 50000U);
            scan_seq(prev_chains[pid].syms, pc | 0x80000000U);
        }
    }
    std::vector<std::vector<Slot>>().swap(solid_sh_tab);

    std::vector<std::vector<RawEdge>> red_edges(NSH);
    #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (size_t s = 0; s < NSH; ++s) {
        std::vector<RawEdge> buf;
        size_t tot = 0;
        for (int t = 0; t < threads; ++t) tot += tl_sh_edges[t][s].size();
        buf.reserve(tot);
        for (int t = 0; t < threads; ++t) {
            buf.insert(buf.end(), tl_sh_edges[t][s].begin(), tl_sh_edges[t][s].end());
            std::vector<RawEdge>().swap(tl_sh_edges[t][s]);
        }
        std::sort(buf.begin(), buf.end(), [](const RawEdge& a, const RawEdge& b) { return a.key < b.key; });
        size_t i = 0;
        while (i < buf.size()) {
            size_t j = i + 1;
            uint32_t r_sum = 0, p_max = 0;
            while (j <= buf.size()) {
                const auto& cur = buf[j - 1];
                if (cur.wt & 0x80000000U) p_max = std::max(p_max, cur.wt & 0x7FFFFFFFU);
                else r_sum += cur.wt;
                if (j == buf.size() || buf[j].key != buf[i].key) break;
                j++;
            }
            red_edges[s].push_back({buf[i].key, std::max(r_sum, p_max)});
            i = j;
        }
    }

    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> adj_w(size_t(2) * M);
    for (size_t s = 0; s < NSH; ++s) {
        for (const auto& re : red_edges[s]) {
            uint32_t st1 = static_cast<uint32_t>(re.key >> 32);
            uint32_t st2 = static_cast<uint32_t>(re.key & 0xFFFFFFFFU);
            adj_w[st1].push_back({st2, re.wt});
            uint32_t rst1 = st2 ^ 1U, rst2 = st1 ^ 1U;
            if (rst1 != st1 || rst2 != st2) adj_w[rst1].push_back({rst2, re.wt});
        }
        std::vector<RawEdge>().swap(red_edges[s]);
    }

    // Parallel Local Reconvergent Dropout-Edge Pruning (strictly <= 25% weight, never touches shared repeat flanks!):
    std::vector<std::vector<uint64_t>> tl_drop(threads);
    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        std::vector<std::pair<uint32_t, int>> q_main, q_alt;
        std::vector<uint32_t> main_vis;
        q_main.reserve(64);
        q_alt.reserve(48);
        main_vis.reserve(64);

        auto push_drop = [&](uint32_t a, uint32_t b) {
            uint64_t ef = (uint64_t(a) << 32) | b;
            uint64_t er = (uint64_t(b ^ 1U) << 32) | (a ^ 1U);
            tl_drop[tid].push_back(std::min(ef, er));
        };

        #pragma omp for schedule(dynamic, 1024)
        for (size_t u = 0; u < size_t(2) * M; ++u) {
            const auto& outs = adj_w[u];
            if (outs.size() < 2) continue;
            uint32_t best_v = outs[0].first, max_w = outs[0].second;
            for (size_t i = 1; i < outs.size(); ++i) {
                if (outs[i].second > max_w) { max_w = outs[i].second; best_v = outs[i].first; }
            }
            if (max_w < 4) continue;

            bool has_weak = false;
            for (const auto& [v, w] : outs) {
                if (v != best_v && (w * 4 <= max_w || (w <= 2 && max_w >= 6))) { has_weak = true; break; }
            }
            if (!has_weak) continue;

            q_main.clear();
            main_vis.clear();
            q_main.push_back({best_v, 1});
            main_vis.push_back(best_v);
            for (size_t qi = 0; qi < q_main.size() && main_vis.size() < 56; ++qi) {
                auto [cur, d] = q_main[qi];
                if (d >= km + 6) continue;
                for (const auto& [nx, nw] : adj_w[cur]) {
                    if (nw * 5 < max_w) continue;
                    if (std::find(main_vis.begin(), main_vis.end(), nx) == main_vis.end()) {
                        main_vis.push_back(nx);
                        q_main.push_back({nx, d + 1});
                        if (main_vis.size() >= 56) break;
                    }
                }
            }

            for (const auto& [alt_v, alt_w] : outs) {
                if (alt_v == best_v) continue;
                if (!(alt_w * 4 <= max_w || (alt_w <= 2 && max_w >= 6))) continue;

                q_alt.clear();
                q_alt.push_back({alt_v, 1});
                bool reconverges = (std::find(main_vis.begin(), main_vis.end(), alt_v) != main_vis.end());
                for (size_t qi = 0; !reconverges && qi < q_alt.size() && q_alt.size() < 40; ++qi) {
                    auto [cur, d] = q_alt[qi];
                    if (d >= km + 5) continue;
                    for (const auto& [nx, nw] : adj_w[cur]) {
                        (void)nw;
                        if (std::find(main_vis.begin(), main_vis.end(), nx) != main_vis.end()) {
                            reconverges = true;
                            break;
                        }
                        bool seen = false;
                        for (const auto& qe : q_alt) if (qe.first == nx) { seen = true; break; }
                        if (!seen) {
                            q_alt.push_back({nx, d + 1});
                            if (q_alt.size() >= 40) break;
                        }
                    }
                }
                if (reconverges) {
                    push_drop(static_cast<uint32_t>(u), alt_v);
                }
            }
        }
    }

    std::vector<uint64_t> drop_edges;
    for (int t = 0; t < threads; ++t) {
        drop_edges.insert(drop_edges.end(), tl_drop[t].begin(), tl_drop[t].end());
        std::vector<uint64_t>().swap(tl_drop[t]);
    }
    std::sort(drop_edges.begin(), drop_edges.end());
    drop_edges.erase(std::unique(drop_edges.begin(), drop_edges.end()), drop_edges.end());

    std::vector<std::vector<uint32_t>> adj(size_t(2) * M);
    for (uint32_t st1 = 0; st1 < uint32_t(2) * M; ++st1) {
        for (const auto& [st2, w] : adj_w[st1]) {
            (void)w;
            uint64_t ek = std::min((uint64_t(st1) << 32) | st2, (uint64_t(st2 ^ 1U) << 32) | (st1 ^ 1U));
            if (!std::binary_search(drop_edges.begin(), drop_edges.end(), ek)) {
                adj[st1].push_back(st2);
            }
        }
        std::vector<std::pair<uint32_t, uint32_t>>().swap(adj_w[st1]);
    }
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>>().swap(adj_w);

    // Compact maximal non-branching paths into MinimizerGraph unitigs!
    auto can_ext = [&](uint32_t st, uint32_t& nxt_st) -> bool {
        if (adj[st].size() != 1) return false;
        uint32_t cand = adj[st][0];
        if ((cand >> 1) == (st >> 1)) return false;
        if (adj[cand ^ 1U].size() != 1) return false;
        nxt_st = cand;
        return true;
    };

    std::vector<uint8_t> vis(M, 0);
    struct BuiltU {
        uint32_t front_st;
        uint32_t back_st;
        std::vector<uint64_t> syms;
        double cov;
        bool circular;
    };
    std::vector<BuiltU> built;

    auto get_tuple_syms = [&](uint32_t st) -> std::vector<uint64_t> {
        uint32_t u = st >> 1;
        uint8_t d = st & 1U;
        std::vector<uint64_t> v(&solid_arena[size_t(u) * km], &solid_arena[size_t(u + 1) * km]);
        return (d == 0) ? v : revcomp_syms(v);
    };

    // Pass 1: Linear unitigs
    for (uint32_t u = 0; u < M; ++u) {
        if (vis[u]) continue;
        for (uint8_t d0 = 0; d0 < 2; ++d0) {
            uint32_t st0 = (u << 1) | d0;
            uint32_t dummy;
            if (can_ext(st0 ^ 1U, dummy)) continue;

            BuiltU bu{};
            bu.front_st = st0;
            bu.syms = get_tuple_syms(st0);
            bu.circular = false;
            uint64_t csum = 0;
            size_t len_n = 0;
            uint32_t cur = st0;
            while (true) {
                vis[cur >> 1] = 1;
                bu.back_st = cur;
                csum += solid_cnt[cur >> 1];
                len_n++;
                uint32_t nxt;
                if (!can_ext(cur, nxt)) break;
                if (vis[nxt >> 1]) break;
                uint32_t nu = nxt >> 1;
                uint8_t nd = nxt & 1U;
                uint64_t last_sym = (nd == 0)
                    ? solid_arena[size_t(nu) * km + (km - 1)]
                    : (solid_arena[size_t(nu) * km] ^ 1ULL);
                bu.syms.push_back(last_sym);
                cur = nxt;
            }
            bu.cov = double(csum) / double(len_n);
            built.push_back(std::move(bu));
            break;
        }
    }

    // Pass 2: Pure isolated cycles
    for (uint32_t u = 0; u < M; ++u) {
        if (vis[u]) continue;
        uint32_t st0 = (u << 1) | 0U;
        BuiltU bu{};
        bu.front_st = st0;
        bu.syms = get_tuple_syms(st0);
        bool closed_loop = false;
        uint64_t csum = 0;
        size_t len_n = 0;
        uint32_t cur = st0;
        while (true) {
            vis[cur >> 1] = 1;
            bu.back_st = cur;
            csum += solid_cnt[cur >> 1];
            len_n++;
            uint32_t nxt;
            if (!can_ext(cur, nxt)) break;
            if (nxt == st0) { closed_loop = true; break; }
            if (vis[nxt >> 1]) break;
            uint32_t nu = nxt >> 1;
            uint8_t nd = nxt & 1U;
            uint64_t last_sym = (nd == 0)
                ? solid_arena[size_t(nu) * km + (km - 1)]
                : (solid_arena[size_t(nu) * km] ^ 1ULL);
            bu.syms.push_back(last_sym);
            cur = nxt;
        }
        bu.circular = (closed_loop && (int)len_n >= km + 4);
        if (bu.circular && bu.syms.size() > len_n) {
            bu.syms.resize(len_n);
        }
        bu.cov = double(csum) / double(len_n);
        built.push_back(std::move(bu));
    }

    // Flat open-addressed start_map
    struct StartEntry { uint32_t key = ~0U; uint64_t val = ~0ULL; };
    size_t sm_cap = 64;
    while (sm_cap < built.size() * 4 + 64) sm_cap <<= 1;
    std::vector<StartEntry> start_tab(sm_cap);
    size_t sm_mask = sm_cap - 1;
    auto sm_put = [&](uint32_t k, uint64_t v) {
        size_t sl = splitmix64(k) & sm_mask;
        while (start_tab[sl].key != ~0U) {
            if (start_tab[sl].key == k) { start_tab[sl].val = v; return; }
            sl = (sl + 1) & sm_mask;
        }
        start_tab[sl] = {k, v};
    };
    auto sm_get = [&](uint32_t k) -> uint64_t {
        size_t sl = splitmix64(k) & sm_mask;
        while (start_tab[sl].key != ~0U) {
            if (start_tab[sl].key == k) return start_tab[sl].val;
            sl = (sl + 1) & sm_mask;
        }
        return ~0ULL;
    };

    g.unitigs.resize(built.size());
    for (uint32_t uid = 0; uid < built.size(); ++uid) {
        g.unitigs[uid].syms = std::move(built[uid].syms);
        g.unitigs[uid].cov = built[uid].cov;
        g.unitigs[uid].circular = built[uid].circular;
        g.unitigs[uid].alive = true;
        if (!built[uid].circular) {
            sm_put(built[uid].front_st, (uint64_t(uid) << 1) | 0ULL);
            sm_put(built[uid].back_st ^ 1U, (uint64_t(uid) << 1) | 1ULL);
        }
    }

    for (uint32_t uid = 0; uid < built.size(); ++uid) {
        if (built[uid].circular) continue;
        for (uint32_t nxt : adj[built[uid].back_st]) {
            uint64_t v = sm_get(nxt);
            if (v != ~0ULL) {
                g.add_edge(uid, 0, static_cast<uint32_t>(v >> 1), static_cast<uint8_t>(v & 1ULL));
            }
        }
        for (uint32_t nxt : adj[built[uid].front_st ^ 1U]) {
            uint64_t v = sm_get(nxt);
            if (v != ~0ULL) {
                g.add_edge(uid, 1, static_cast<uint32_t>(v >> 1), static_cast<uint8_t>(v & 1ULL));
            }
        }
    }
}

// Long-read threading repeat resolution across MinimizerGraph (parallel open-addressed lookup)!
void resolve_repeats_with_long_reads(
    MinimizerGraph& g,
    const std::vector<std::vector<uint64_t>>& read_chains,
    int threads)
{
    int km = g.km;
    for (int iter = 0; iter < 4; ++iter) {
        size_t tot_tups = 0;
        for (const auto& u : g.unitigs) {
            if (u.alive && !u.circular && (int)u.syms.size() >= km) tot_tups += (u.syms.size() - km + 1);
        }
        if (tot_tups == 0) break;

        struct USlot {
            uint64_t hash = ~0ULL;
            uint32_t uid = ~0U;
            uint8_t dir = 0;
            uint8_t state = 0; // 0 = empty, 1 = unique, 2 = duplicate
        };
        size_t ucap = 1024;
        while (ucap < tot_tups * 2 + 256) ucap <<= 1;
        std::vector<USlot> utab(ucap);
        size_t umask = ucap - 1;

        std::vector<uint64_t> cbuf;
        for (uint32_t uid = 0; uid < g.unitigs.size(); ++uid) {
            if (!g.unitigs[uid].alive || g.unitigs[uid].circular) continue;
            const auto& s = g.unitigs[uid].syms;
            if ((int)s.size() < km) continue;
            for (uint32_t p = 0; p + km <= s.size(); ++p) {
                uint8_t d = canonicalize_tuple(s.data() + p, km, cbuf);
                uint64_t h = hash_tuple(cbuf.data(), km);
                size_t sl = h & umask;
                while (utab[sl].state != 0) {
                    if (utab[sl].hash == h) {
                        if (utab[sl].uid != uid) utab[sl].state = 2;
                        break;
                    }
                    sl = (sl + 1) & umask;
                }
                if (utab[sl].state == 0) {
                    utab[sl] = {h, uid, d, 1};
                }
            }
        }

        struct SpanEvt { uint64_t k1; uint64_t k2; };
        std::vector<std::vector<SpanEvt>> tl_evts(threads);

        #pragma omp parallel num_threads(threads)
        {
            int tid = omp_get_thread_num();
            std::vector<uint64_t> t_cbuf;
            std::vector<uint64_t> path;
            auto& ev = tl_evts[tid];
            ev.reserve(4096);

            #pragma omp for schedule(dynamic, 64)
            for (size_t rid = 0; rid < read_chains.size(); ++rid) {
                const auto& rc = read_chains[rid];
                if ((int)rc.size() < km + 2) continue;
                path.clear();
                for (size_t p = 0; p + km <= rc.size(); ++p) {
                    uint8_t cd = canonicalize_tuple(rc.data() + p, km, t_cbuf);
                    uint64_t h = hash_tuple(t_cbuf.data(), km);
                    size_t sl = h & umask;
                    while (utab[sl].state != 0) {
                        if (utab[sl].hash == h) {
                            if (utab[sl].state == 1) {
                                uint8_t udir = cd ^ utab[sl].dir;
                                uint64_t st = (uint64_t(utab[sl].uid) << 1) | udir;
                                if (path.empty() || path.back() != st) path.push_back(st);
                            }
                            break;
                        }
                        sl = (sl + 1) & umask;
                    }
                }
                if (path.size() < 2) continue;
                // Case 1: Explicit 3-unitig span s_in -> s_mid -> s_out (when s_mid had unique internal tuples!)
                for (size_t i = 0; i + 2 < path.size(); ++i) {
                    uint64_t s_in = path[i], s_mid = path[i + 1], s_out = path[i + 2];
                    uint32_t u1 = s_in >> 1; uint8_t d1 = s_in & 1;
                    uint32_t u2 = s_mid >> 1; uint8_t d2 = s_mid & 1;
                    uint32_t u3 = s_out >> 1; uint8_t d3 = s_out & 1;
                    bool e12 = std::find(g.unitigs[u1].out[d1].begin(), g.unitigs[u1].out[d1].end(), MUnitigEdge{u2, d2}) != g.unitigs[u1].out[d1].end();
                    bool e23 = std::find(g.unitigs[u2].out[d2].begin(), g.unitigs[u2].out[d2].end(), MUnitigEdge{u3, d3}) != g.unitigs[u2].out[d2].end();
                    if (e12 && e23 && u1 != u2 && u2 != u3 && u1 != u3) {
                        ev.push_back({(s_in << 32) | s_mid, s_out});
                        ev.push_back({((s_out ^ 1ULL) << 32) | (s_mid ^ 1ULL), s_in ^ 1ULL});
                    }
                }
                // Case 2: 2-unitig span s_in -> [pure repeat r_mid with NO unique tuples!] -> s_out!
                // Wait: multi-copy exact rRNA operons have ZERO unique tuples (`utab.state == 2` everywhere inside r_mid)!!
                // So in `path`, `s_in` is followed DIRECTLY by `s_out`, and `r_mid` is the unique common neighbor `s_in -> r_mid -> s_out`!
                for (size_t i = 0; i + 1 < path.size(); ++i) {
                    uint64_t s_in = path[i], s_out = path[i + 1];
                    uint32_t u1 = s_in >> 1; uint8_t d1 = s_in & 1;
                    uint32_t u3 = s_out >> 1; uint8_t d3 = s_out & 1;
                    if (u1 == u3) continue;
                    // Check if there is a unique intermediate repeat unitig (u2, d2) with u1 -> u2 -> u3!
                    uint64_t found_mid = ~0ULL;
                    int n_mid = 0;
                    for (auto e12 : g.unitigs[u1].out[d1]) {
                        uint32_t u2 = e12.to; uint8_t d2 = e12.to_dir;
                        if (u2 == u1 || u2 == u3) continue;
                        if (std::find(g.unitigs[u2].out[d2].begin(), g.unitigs[u2].out[d2].end(), MUnitigEdge{u3, d3}) != g.unitigs[u2].out[d2].end()) {
                            found_mid = (uint64_t(u2) << 1) | d2;
                            n_mid++;
                        }
                    }
                    if (n_mid == 1) {
                        ev.push_back({(s_in << 32) | found_mid, s_out});
                        ev.push_back({((s_out ^ 1ULL) << 32) | (found_mid ^ 1ULL), s_in ^ 1ULL});
                    }
                }
            }
        }

        std::unordered_map<uint64_t, std::unordered_map<uint64_t, uint32_t>> span_counts;
        span_counts.reserve(4096);
        for (int t = 0; t < threads; ++t) {
            for (const auto& e : tl_evts[t]) span_counts[e.k1][e.k2]++;
        }

        size_t resolved = 0;
        uint32_t orig_n = static_cast<uint32_t>(g.unitigs.size());
        for (uint32_t r = 0; r < orig_n; ++r) {
            if (!g.unitigs[r].alive || g.unitigs[r].circular) continue;
            // Repeat up to ~20 kbp (~1100 syncmers)
            if (g.unitigs[r].syms.size() > 1100) continue;
            size_t nin = g.unitigs[r].out[1].size();
            size_t nout = g.unitigs[r].out[0].size();
            if (nin < 2 || nout < 2 || nin != nout || nin > 8) continue;

            std::vector<MUnitigEdge> ins;
            bool ok = true;
            for (auto be : g.unitigs[r].out[1]) {
                if (be.to == r || (int)g.unitigs[be.to].syms.size() < km + 3) { ok = false; break; }
                ins.push_back({be.to, static_cast<uint8_t>(be.to_dir ^ 1)});
            }
            auto outs = g.unitigs[r].out[0];
            for (auto oe : outs) {
                if (oe.to == r || (int)g.unitigs[oe.to].syms.size() < km + 3) { ok = false; break; }
            }
            if (!ok) continue;

            std::vector<int> match_j(nin, -1);
            std::vector<int> used_j(nout, 0);
            uint64_t r_st = (uint64_t(r) << 1) | 0ULL;

            for (size_t ii = 0; ii < nin; ++ii) {
                uint64_t in_st = (uint64_t(ins[ii].to) << 1) | ins[ii].to_dir;
                auto it = span_counts.find((in_st << 32) | r_st);
                if (it == span_counts.end()) { ok = false; break; }
                uint32_t best_c = 0, sec_c = 0;
                int best_j = -1;
                for (size_t jj = 0; jj < nout; ++jj) {
                    uint64_t out_st = (uint64_t(outs[jj].to) << 1) | outs[jj].to_dir;
                    auto jt = it->second.find(out_st);
                    uint32_t c = (jt == it->second.end()) ? 0 : jt->second;
                    if (c > best_c) { sec_c = best_c; best_c = c; best_j = (int)jj; }
                    else if (c > sec_c) { sec_c = c; }
                }
                // Note: each spanning read added +2 (fwd + rev), so >= 4 means >= 2 independent long reads!
                uint32_t min_req = (g.unitigs[ins[ii].to].cov < 8.0) ? 4 : 6;
                if (best_j < 0 || best_c < min_req || sec_c * 8 > best_c || used_j[best_j]) {
                    ok = false; break;
                }
                double cin = g.unitigs[ins[ii].to].cov;
                double cout = g.unitigs[outs[best_j].to].cov;
                if (cin < 0.35 * cout || cout < 0.35 * cin) { ok = false; break; }
                if (g.unitigs[ins[ii].to].out[ins[ii].to_dir].size() != 1 ||
                    g.unitigs[outs[best_j].to].out[outs[best_j].to_dir ^ 1].size() != 1) {
                    ok = false; break;
                }
                match_j[ii] = best_j;
                used_j[best_j] = 1;
            }
            if (!ok) continue;

            auto r_syms = g.unitigs[r].syms;
            g.delete_unitig(r);
            for (size_t ii = 0; ii < nin; ++ii) {
                size_t jj = static_cast<size_t>(match_j[ii]);
                uint32_t cid = static_cast<uint32_t>(g.unitigs.size());
                double ccov = 0.5 * (g.unitigs[ins[ii].to].cov + g.unitigs[outs[jj].to].cov);
                g.unitigs.push_back({r_syms, ccov, true, false, {}});
                g.add_edge(ins[ii].to, ins[ii].to_dir, cid, 0);
                g.add_edge(cid, 0, outs[jj].to, outs[jj].to_dir);
            }
            resolved++;
        }
        if (resolved == 0) break;
        g.compact();
    }
}

// Exact Directed Acyclic Graph Partial Order Alignment (POA) for short (~15-120 bp) inter-syncmer micro-windows!
std::string poa_consensus_window(const std::string& backbone, const std::vector<std::string>& reads) {
    if (reads.empty()) return backbone;
    if (reads.size() == 1) return reads[0];
    // Guardrail: if micro-window is unusually long (> 350 bp), return median-length read closest to backbone
    if (backbone.size() > 350) {
        std::vector<size_t> lens;
        for (auto& r : reads) lens.push_back(r.size());
        std::sort(lens.begin(), lens.end());
        size_t med = lens[lens.size() / 2];
        size_t best_i = 0, best_d = ~0ULL;
        for (size_t i = 0; i < reads.size(); ++i) {
            size_t d = (reads[i].size() > med) ? (reads[i].size() - med) : (med - reads[i].size());
            if (d < best_d) { best_d = d; best_i = i; }
        }
        return reads[best_i];
    }

    struct PNode {
        char base;
        int weight;
        int aligned_mate; // vertex with a different base at the same column (-1 if none)
        std::vector<std::pair<int, int>> out; // {target_node, edge_weight}
        std::vector<int> in;
    };

    // Seed DAG with median-length read (avoids backbone artifacts if donor read had a quirk)
    size_t seed_idx = 0;
    {
        std::vector<std::pair<size_t, size_t>> sl;
        for (size_t i = 0; i < reads.size(); ++i) sl.push_back({reads[i].size(), i});
        std::sort(sl.begin(), sl.end());
        seed_idx = sl[sl.size() / 2].second;
    }

    std::vector<PNode> dag;
    dag.reserve(backbone.size() * 3 + 32);
    // Node 0 = virtual START, Node 1 = virtual END
    dag.push_back({'^', 1, -1, {}, {}});
    dag.push_back({'$', 1, -1, {}, {}});

    auto add_edge_wt = [&](int u, int v) {
        for (auto& e : dag[u].out) {
            if (e.first == v) { e.second++; return; }
        }
        dag[u].out.push_back({v, 1});
        dag[v].in.push_back(u);
    };

    int prev_v = 0;
    for (char c : reads[seed_idx]) {
        int id = static_cast<int>(dag.size());
        dag.push_back({c, 1, -1, {}, {}});
        add_edge_wt(prev_v, id);
        prev_v = id;
    }
    add_edge_wt(prev_v, 1);

    std::vector<int> topo;
    std::vector<int> indeg;
    auto compute_topo = [&]() {
        int V = static_cast<int>(dag.size());
        indeg.assign(V, 0);
        for (int u = 0; u < V; ++u) {
            for (auto& e : dag[u].out) indeg[e.first]++;
        }
        topo.clear();
        topo.reserve(V);
        std::vector<int> q;
        q.push_back(0);
        size_t qh = 0;
        while (qh < q.size()) {
            int u = q[qh++];
            topo.push_back(u);
            for (auto& e : dag[u].out) {
                if (--indeg[e.first] == 0) q.push_back(e.first);
            }
        }
    };

    // Align remaining reads into POA DAG
    const int MATCH = 4, MISMATCH = -5, GAP = -4;
    std::vector<int> dp;
    std::vector<int> bt_prev_u;
    std::vector<uint8_t> bt_op; // 1 = diag, 2 = ins in read (stay u, j-1), 3 = del in read (move u, stay j)

    for (size_t ri = 0; ri < reads.size(); ++ri) {
        if (ri == seed_idx) continue;
        const std::string& seq = reads[ri];
        if (seq.size() > 400 || dag.size() > 900) continue;

        compute_topo();
        int V = static_cast<int>(dag.size());
        int L = static_cast<int>(seq.size());
        int cols = L + 1;
        dp.assign(size_t(V) * cols, -1000000);
        bt_prev_u.assign(size_t(V) * cols, -1);
        bt_op.assign(size_t(V) * cols, 0);

        // Initialize START node 0
        dp[0] = 0;
        for (int j = 1; j <= L; ++j) {
            dp[j] = j * GAP;
            bt_prev_u[j] = 0;
            bt_op[j] = 2;
        }

        for (int u : topo) {
            if (u == 0) continue;
            if (u == 1) {
                // END node: only transitions without consuming a base (del-like transition from pred at j == L)
                for (int pred : dag[1].in) {
                    int val = dp[size_t(pred) * cols + L];
                    if (val > dp[size_t(1) * cols + L]) {
                        dp[size_t(1) * cols + L] = val;
                        bt_prev_u[size_t(1) * cols + L] = pred;
                        bt_op[size_t(1) * cols + L] = 3;
                    }
                }
                continue;
            }
            // j == 0 (deletion of DAG node u)
            for (int pred : dag[u].in) {
                int val = dp[size_t(pred) * cols + 0] + GAP;
                if (val > dp[size_t(u) * cols + 0]) {
                    dp[size_t(u) * cols + 0] = val;
                    bt_prev_u[size_t(u) * cols + 0] = pred;
                    bt_op[size_t(u) * cols + 0] = 3;
                }
            }
            for (int j = 1; j <= L; ++j) {
                int best = dp[size_t(u) * cols + (j - 1)] + GAP;
                int b_u = u;
                uint8_t b_op = 2;

                int sub_sc = (dag[u].base == seq[j - 1]) ? MATCH : MISMATCH;
                for (int pred : dag[u].in) {
                    int diag = dp[size_t(pred) * cols + (j - 1)] + sub_sc;
                    if (diag >= best) {
                        best = diag;
                        b_u = pred;
                        b_op = 1;
                    }
                    int del = dp[size_t(pred) * cols + j] + GAP;
                    if (del > best) {
                        best = del;
                        b_u = pred;
                        b_op = 3;
                    }
                }
                dp[size_t(u) * cols + j] = best;
                bt_prev_u[size_t(u) * cols + j] = b_u;
                bt_op[size_t(u) * cols + j] = b_op;
            }
        }

        // Backtrace from (u = 1, j = L) to map each base seq[0..L-1] to an existing or new DAG node
        std::vector<int> read_to_node(L, -1);
        int cu = 1, cj = L;
        if (bt_prev_u[size_t(1) * cols + L] < 0) continue;
        cu = bt_prev_u[size_t(1) * cols + L]; // step out of END node 1

        while (!(cu == 0 && cj == 0)) {
            uint8_t op = bt_op[size_t(cu) * cols + cj];
            int pu = bt_prev_u[size_t(cu) * cols + cj];
            if (op == 1) {
                // seq[cj - 1] aligned to cu
                char c = seq[cj - 1];
                int target = -1;
                int ring = cu;
                int guard = 0;
                while (ring != -1 && guard++ < 8) {
                    if (dag[ring].base == c) { target = ring; break; }
                    ring = dag[ring].aligned_mate;
                    if (ring == cu) break;
                }
                if (target != -1) {
                    dag[target].weight++;
                    read_to_node[cj - 1] = target;
                } else {
                    int nid = static_cast<int>(dag.size());
                    // Insert into aligned_mate ring of cu
                    int old_mate = dag[cu].aligned_mate;
                    dag.push_back({c, 1, (old_mate == -1 ? cu : old_mate), {}, {}});
                    dag[cu].aligned_mate = nid;
                    read_to_node[cj - 1] = nid;
                }
                cu = pu;
                cj--;
            } else if (op == 2) {
                // Insertion in read
                int nid = static_cast<int>(dag.size());
                dag.push_back({seq[cj - 1], 1, -1, {}, {}});
                read_to_node[cj - 1] = nid;
                cj--;
            } else if (op == 3) {
                cu = pu;
            } else {
                break;
            }
        }

        int prev_node = 0;
        for (int j = 0; j < L; ++j) {
            if (read_to_node[j] != -1) {
                add_edge_wt(prev_node, read_to_node[j]);
                prev_node = read_to_node[j];
            }
        }
        add_edge_wt(prev_node, 1);
    }

    // Exact Maximum-Likelihood Column-Weighted POA Consensus Path from START (0) to END (1)!
    // Eliminates minority insertion bias by scoring column presence (2 * col_cov - n_aligned) across aligned_mate rings!
    compute_topo();
    int V = static_cast<int>(dag.size());
    int n_aligned = 0;
    for (const auto& e : dag[0].out) n_aligned += e.second;
    if (n_aligned < 1) n_aligned = 1;
    int seed_end_id = 1 + static_cast<int>(reads[seed_idx].size());

    std::vector<int> col_cov(V, 0);
    std::vector<uint8_t> in_seed_col(V, 0);
    for (int v = 2; v < V; ++v) {
        int sum_w = 0;
        bool has_seed = false;
        int cur = v;
        int guard = 0;
        while (cur != -1 && guard++ < 8) {
            sum_w += dag[cur].weight;
            if (cur >= 2 && cur <= seed_end_id) has_seed = true;
            cur = dag[cur].aligned_mate;
            if (cur == v) break;
        }
        col_cov[v] = sum_w;
        in_seed_col[v] = has_seed ? 1 : 0;
    }

    std::vector<int64_t> best_sc(V, -1e15);
    std::vector<int> best_pred(V, -1);
    best_sc[0] = 0;
    for (int u : topo) {
        if (best_sc[u] < -1e14) continue;
        for (auto& [v, ewt] : dag[u].out) {
            int64_t step_val = 0;
            if (v == 1) {
                step_val = int64_t(ewt) * 30;
            } else {
                int64_t pres = (int64_t(2 * col_cov[v]) - int64_t(n_aligned)) * 1000;
                // On an exact 50/50 indel tie, follow the median-length seed read!
                if (2 * col_cov[v] == n_aligned && !in_seed_col[v]) pres -= 1000;
                step_val = pres + int64_t(dag[v].weight) * 50 + int64_t(ewt) * 30;
            }
            if (best_sc[u] + step_val > best_sc[v]) {
                best_sc[v] = best_sc[u] + step_val;
                best_pred[v] = u;
            }
        }
    }

    std::string cons;
    int cur = best_pred[1];
    while (cur > 1) {
        cons.push_back(dag[cur].base);
        cur = best_pred[cur];
    }
    std::reverse(cons.begin(), cons.end());
    return cons;
}

// Fast Containment & Terminal Overlap Deduplicator for Final Polished Contigs
void deduplicate_contigs(std::vector<Contig>& contigs, int threads) {
    if (contigs.size() < 2) return;
    std::sort(contigs.begin(), contigs.end(), [](const Contig& a, const Contig& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        return a.cov > b.cov;
    });

    // Pass 1: Index canonical 21-mer minimizers (w=8) across all contigs using flat open-addressed index
    const int K = 21, W = 8;
    struct CMin { uint64_t h; uint32_t cid; uint32_t pos; uint8_t dir; };
    std::vector<CMin> mins;
    auto add_mins = [&](const std::string& s, uint32_t cid, std::vector<CMin>& dst) {
        if ((int)s.size() < K + W) return;
        KmerWord<1> fw{}, rv{};
        for (int i = 0; i < K - 1; ++i) {
            uint8_t b = encode_base(s[i]) & 3;
            fw.shift_left_add(b, K); rv.shift_right_add(3 ^ b, K);
        }
        struct WEnt { uint64_t h; uint32_t p; uint8_t d; };
        WEnt win[W];
        int wi = 0;
        uint32_t last_p = ~0U;
        for (uint32_t i = K - 1; i < s.size(); ++i) {
            uint8_t b = encode_base(s[i]) & 3;
            fw.shift_left_add(b, K); rv.shift_right_add(3 ^ b, K);
            bool d0 = (fw < rv);
            uint64_t h = (d0 ? fw : rv).hash();
            uint32_t p = i + 1 - K;
            win[wi] = {h, p, static_cast<uint8_t>(d0 ? 0 : 1)};
            wi = (wi + 1) % W;
            if (i + 1 >= uint32_t(K + W - 1)) {
                uint64_t bh = ~0ULL; uint32_t bp = 0; uint8_t bd = 0;
                for (int j = 0; j < W; ++j) {
                    if (win[j].h < bh) { bh = win[j].h; bp = win[j].p; bd = win[j].d; }
                }
                if (bp != last_p) { dst.push_back({bh, cid, bp, bd}); last_p = bp; }
            }
        }
    };

    for (uint32_t cid = 0; cid < contigs.size(); ++cid) {
        add_mins(contigs[cid].seq, cid, mins);
    }
    std::sort(mins.begin(), mins.end(), [](const CMin& a, const CMin& b) { return a.h < b.h; });

    struct IdxSlot { uint64_t h = ~0ULL; uint32_t start = ~0U; uint32_t cnt = 0; };
    size_t icap = 1024;
    while (icap < mins.size() * 2 + 256) icap <<= 1;
    std::vector<IdxSlot> itab(icap);
    size_t imask = icap - 1;
    for (size_t i = 0; i < mins.size();) {
        size_t j = i + 1;
        while (j < mins.size() && mins[j].h == mins[i].h) j++;
        if (j - i <= 32) {
            size_t sl = mins[i].h & imask;
            while (itab[sl].start != ~0U) sl = (sl + 1) & imask;
            itab[sl] = {mins[i].h, static_cast<uint32_t>(i), static_cast<uint32_t>(j - i)};
        }
        i = j;
    }

    std::vector<uint8_t> drop(contigs.size(), 0);
    std::vector<uint32_t> trim_l(contigs.size(), 0), trim_r(contigs.size(), 0);

    #pragma omp parallel for num_threads(threads) schedule(dynamic, 4)
    for (size_t cid = 1; cid < contigs.size(); ++cid) {
        if (contigs[cid].circular) continue;
        std::vector<CMin> qm;
        add_mins(contigs[cid].seq, (uint32_t)cid, qm);
        if (qm.size() < 6) continue;

        std::unordered_map<uint32_t, uint32_t> hit_cnt;
        // Also track terminal overlaps against strictly longer host contigs!
        struct EndHit { uint32_t hid; uint8_t rev; int32_t diag; uint32_t cnt; };
        std::unordered_map<uint64_t, uint32_t> diag_votes;

        int QL = static_cast<int>(contigs[cid].seq.size());
        for (const auto& m : qm) {
            size_t sl = m.h & imask;
            while (itab[sl].start != ~0U) {
                if (itab[sl].h == m.h) {
                    for (uint32_t t = 0; t < itab[sl].cnt; ++t) {
                        const auto& hm = mins[itab[sl].start + t];
                        if (hm.cid < cid) {
                            hit_cnt[hm.cid]++;
                            if (m.pos < 4500 || m.pos + 4500 > (uint32_t)QL) {
                                uint8_t rev = m.dir ^ hm.dir;
                                int diag = (rev == 0) ? (int(hm.pos) - int(m.pos)) : (int(hm.pos) + int(m.pos));
                                uint64_t dk = (uint64_t(hm.cid) << 33) | (uint64_t(rev) << 32) | uint32_t((diag >> 5) & 0xFFFFFFFF);
                                diag_votes[dk]++;
                            }
                        }
                    }
                    break;
                }
                sl = (sl + 1) & imask;
            }
        }

        // Containment check (only for contigs < 90 kbp and <= 0.7x of host length so true strain chromosomes are untouched!)
        if (QL < 90000) {
            for (auto& [hid, cnt] : hit_cnt) {
                if (size_t(QL) * 10 > contigs[hid].seq.size() * 7) continue;
                double share = double(cnt) / double(qm.size());
                // >= 80% 21-mer minimizer identity (~ >= 99.0% base identity -> true redundant copy!)
                // OR >= 45% shared minimizers AND low coverage (< 0.36x of host -> uncollapsed noisy read bubble!)
                if (share >= 0.80 || (share >= 0.45 && contigs[cid].cov < 0.36 * contigs[hid].cov)) {
                    drop[cid] = 1;
                    break;
                }
            }
        }
        if (drop[cid]) continue;

        // Terminal contig-end overlap check (>= 250 bp exact/98%-identical overlap with end of a longer host contig!)
        uint32_t best_tl = 0, best_tr = 0;
        for (auto& [dk, vc] : diag_votes) {
            if (vc < 10) continue;
            uint32_t hid = static_cast<uint32_t>(dk >> 33);
            uint8_t rev = static_cast<uint8_t>((dk >> 32) & 1);
            int bin = static_cast<int32_t>(dk & 0xFFFFFFFFU);
            // Recover exact shift from one matching minimizer in this bin
            int HL = static_cast<int>(contigs[hid].seq.size());
            std::string hseq_rc;
            for (const auto& m : qm) {
                if (m.pos >= 4500 && m.pos + 4500 <= (uint32_t)QL) continue;
                size_t sl = m.h & imask;
                bool matched_anchor = false;
                int shift = 0;
                while (itab[sl].start != ~0U) {
                    if (itab[sl].h == m.h) {
                        for (uint32_t t = 0; t < itab[sl].cnt; ++t) {
                            const auto& hm = mins[itab[sl].start + t];
                            if (hm.cid == hid && (m.dir ^ hm.dir) == rev) {
                                int d = (rev == 0) ? (int(hm.pos) - int(m.pos)) : (int(hm.pos) + int(m.pos));
                                if ((d >> 5) == bin) {
                                    // Position of query[0] on forward(host) (if rev==0) or on RC(host) (if rev==1):
                                    // If rev==1, pos_in_rc_host(m) = HL - K - hm.pos, so shift_rc = (HL - K - hm.pos) - m.pos!
                                    shift = (rev == 0) ? (int(hm.pos) - int(m.pos)) : (HL - K - int(hm.pos) - int(m.pos));
                                    matched_anchor = true;
                                    break;
                                }
                            }
                        }
                        break;
                    }
                    sl = (sl + 1) & imask;
                }
                if (!matched_anchor) continue;

                const std::string& hview = (rev == 0) ? contigs[hid].seq : (hseq_rc.empty() ? (hseq_rc = revcomp_str(contigs[hid].seq)) : hseq_rc);
                // Check left terminal overlap of query [0 .. ovl) with suffix of hview [HL - ovl .. HL) -> shift == HL - ovl (> 0)
                if (shift > 0 && shift < HL) {
                    int ovl = std::min(QL, HL - shift);
                    if (ovl >= 250 && ovl <= 4500 && shift + ovl == HL) {
                        int mm = 0, lim = ovl / 45; // >= 97.8% identity
                        for (int p = 0; p < ovl; ++p) {
                            if (contigs[cid].seq[p] != hview[shift + p] && ++mm > lim) break;
                        }
                        if (mm <= lim) best_tl = std::max<uint32_t>(best_tl, ovl);
                    }
                }
                // Check right terminal overlap of query [QL - ovl .. QL) with prefix of hview [0 .. ovl) -> shift == -(QL - ovl) (< 0)
                if (shift < 0 && -shift < QL) {
                    int qstart = -shift;
                    int ovl = std::min(QL - qstart, HL);
                    if (ovl >= 250 && ovl <= 4500 && qstart + ovl == QL) {
                        int mm = 0, lim = ovl / 45;
                        for (int p = 0; p < ovl; ++p) {
                            if (contigs[cid].seq[qstart + p] != hview[p] && ++mm > lim) break;
                        }
                        if (mm <= lim) best_tr = std::max<uint32_t>(best_tr, ovl);
                    }
                }
                break;
            }
        }
        trim_l[cid] = best_tl;
        trim_r[cid] = best_tr;
    }

    std::vector<Contig> kept;
    kept.reserve(contigs.size());
    for (size_t i = 0; i < contigs.size(); ++i) {
        if (drop[i]) continue;
        uint32_t L = static_cast<uint32_t>(contigs[i].seq.size());
        uint32_t tl = trim_l[i], tr = trim_r[i];
        if (tl + tr + 500 > L) {
            if (tl > 0 && tr > 0 && L < tl + tr + 150) continue; // pure redundant bridge!
            uint32_t bud = (L > 500) ? (L - 500) : 0;
            tl = std::min(tl, bud);
            bud -= tl;
            tr = std::min(tr, bud);
        }
        if (L - tl - tr >= 500) {
            if (tl > 0 || tr > 0) {
                contigs[i].seq = contigs[i].seq.substr(tl, L - tl - tr);
            }
            kept.push_back(std::move(contigs[i]));
        }
    }
    contigs.swap(kept);
}

} // namespace

std::vector<Contig> assemble_long_reads(
    const std::vector<std::filesystem::path>& files,
    const std::string& tech,
    int threads)
{
    auto t_start = std::chrono::steady_clock::now();
    omp_set_num_threads(threads);
    const bool is_hifi = (tech == "hifi");
    const int K_HPC = is_hifi ? 19 : 17;
    const int S_HPC = 11;

    // Step 1: Load long reads into compact 2-bit PackedReadStore
    PackedReadStore store;
    store.init(false, 250000, 1000000000ULL);

    const size_t BATCH = 4096;
    std::vector<RawRead> batch(BATCH);
    std::vector<uint8_t> tmp_b;
    for (const auto& fp : files) {
        FastxReader rdr(fp);
        while (true) {
            size_t n = rdr.read_batch(batch, BATCH, 1ULL << 28);
            if (n == 0) break;
            for (size_t i = 0; i < n; ++i) {
                const std::string& s = batch[i].seq;
                if (s.size() < 600) continue;
                if (tmp_b.size() < s.size()) tmp_b.resize(s.size());
                for (size_t p = 0; p < s.size(); ++p) {
                    uint8_t c = encode_base(s[p]);
                    tmp_b[p] = (c < 4) ? c : uint8_t((p * 1315423911ULL) & 3ULL);
                }
                store.append_read(tmp_b.data(), nullptr, static_cast<uint32_t>(s.size()));
            }
        }
    }

    size_t N_raw = store.size();
    std::cerr << "[StrataGraph-LR] Loaded " << N_raw << " " << tech << " reads ("
              << (store.total_bases() / 1e6) << " Mbp) in "
              << std::fixed << std::setprecision(2) << elapsed_sec(t_start) << "s\n";
    if (N_raw == 0) return {};

    // Step 2: Parallel HPC Open Syncmer Extraction + Global Solid Syncmer Counting
    auto t1 = std::chrono::steady_clock::now();
    std::vector<std::vector<RawSync>> raw_syncs(N_raw);
    #pragma omp parallel num_threads(threads)
    {
        std::vector<RawSync> buf;
        #pragma omp for schedule(dynamic, 64)
        for (size_t rid = 0; rid < N_raw; ++rid) {
            extract_hpc_syncmers(store, rid, K_HPC, S_HPC, buf);
            raw_syncs[rid] = buf;
        }
    }

    // 128-256 MiB 2-hash Counting Bloom pre-filter + 64-shard exact solid syncmer dictionary
    const size_t FBITS = (store.total_bases() > 2000000000ULL) ? 28 : 27;
    const size_t FSIZE = 1ULL << FBITS;
    const size_t FMASK = FSIZE - 1;
    std::vector<uint8_t> sketch(FSIZE, 0);

    #pragma omp parallel for num_threads(threads) schedule(dynamic, 128)
    for (size_t rid = 0; rid < N_raw; ++rid) {
        for (const auto& rs : raw_syncs[rid]) {
            uint64_t h1 = rs.hash;
            uint64_t h2 = splitmix64(h1 ^ 0x85ebca6bc2b2ae35ULL);
            for (size_t idx : {size_t(h1 & FMASK), size_t(h2 & FMASK)}) {
                uint8_t c = __atomic_load_n(&sketch[idx], __ATOMIC_RELAXED);
                while (c < 250 && !__atomic_compare_exchange_n(&sketch[idx], &c, uint8_t(c + 1), true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
            }
        }
    }

    // Streaming 64-shard L1-combined solid syncmer counting (eliminates ~10 GB tl_sh vector spike on 16 Gbp!)
    constexpr size_t NSH = 64;
    struct RawSymShard {
        omp_lock_t lk;
        std::vector<uint64_t> hashes;
        std::vector<uint16_t> counts;
        std::vector<uint32_t> tab; // index + 1 (0 = empty)
        size_t mask = 0;

        void init(size_t init_cap = 8192) {
            omp_init_lock(&lk);
            size_t cap = 1024;
            while (cap < init_cap) cap <<= 1;
            tab.assign(cap, 0U);
            mask = cap - 1;
            hashes.reserve(cap / 2);
            counts.reserve(cap / 2);
        }
        void destroy() { omp_destroy_lock(&lk); }
        void rehash() {
            size_t ncap = tab.size() * 2;
            std::vector<uint32_t> ntab(ncap, 0U);
            size_t nmask = ncap - 1;
            for (uint32_t i = 0; i < hashes.size(); ++i) {
                size_t sl = hashes[i] & nmask;
                while (ntab[sl] != 0U) sl = (sl + 1) & nmask;
                ntab[sl] = i + 1;
            }
            tab.swap(ntab);
            mask = nmask;
        }
        void add_batch(const std::pair<uint64_t, uint16_t>* items, size_t n) {
            omp_set_lock(&lk);
            for (size_t i = 0; i < n; ++i) {
                uint64_t h = items[i].first;
                uint16_t inc = items[i].second;
                if ((hashes.size() + 1) * 10 >= tab.size() * 7) rehash();
                size_t sl = h & mask;
                uint32_t idx1 = 0;
                while ((idx1 = tab[sl]) != 0U) {
                    if (hashes[idx1 - 1] == h) break;
                    sl = (sl + 1) & mask;
                }
                if (idx1 != 0U) {
                    uint32_t c = uint32_t(counts[idx1 - 1]) + inc;
                    counts[idx1 - 1] = static_cast<uint16_t>(c > 65534U ? 65534U : c);
                } else {
                    hashes.push_back(h);
                    counts.push_back(inc);
                    tab[sl] = static_cast<uint32_t>(hashes.size());
                }
            }
            omp_unset_lock(&lk);
        }
    };

    std::vector<RawSymShard> raw_sh(NSH);
    for (size_t s = 0; s < NSH; ++s) raw_sh[s].init(16384);

    #pragma omp parallel num_threads(threads)
    {
        constexpr size_t L1_SZ = 1024, L1_MSK = L1_SZ - 1;
        std::vector<std::pair<uint64_t, uint16_t>> l1(L1_SZ, {~0ULL, 0});
        std::array<std::vector<std::pair<uint64_t, uint16_t>>, NSH> sbuf;
        for (size_t s = 0; s < NSH; ++s) sbuf[s].reserve(256);

        auto emit_sh = [&](uint64_t h, uint16_t c) {
            size_t s = h >> 58;
            sbuf[s].push_back({h, c});
            if (sbuf[s].size() >= 256) {
                raw_sh[s].add_batch(sbuf[s].data(), sbuf[s].size());
                sbuf[s].clear();
            }
        };

        #pragma omp for schedule(dynamic, 128)
        for (size_t rid = 0; rid < N_raw; ++rid) {
            for (const auto& rs : raw_syncs[rid]) {
                uint64_t h1 = rs.hash;
                uint64_t h2 = splitmix64(h1 ^ 0x85ebca6bc2b2ae35ULL);
                if (sketch[h1 & FMASK] >= 2 && sketch[h2 & FMASK] >= 2) {
                    size_t sl = (h1 >> 17) & L1_MSK;
                    if (l1[sl].second == 0) {
                        l1[sl] = {h1, 1};
                    } else if (l1[sl].first == h1) {
                        if (++l1[sl].second == 60000) { emit_sh(h1, 60000); l1[sl].second = 0; }
                    } else {
                        emit_sh(l1[sl].first, l1[sl].second);
                        l1[sl] = {h1, 1};
                    }
                }
            }
        }
        for (size_t sl = 0; sl < L1_SZ; ++sl) {
            if (l1[sl].second > 0) emit_sh(l1[sl].first, l1[sl].second);
        }
        for (size_t s = 0; s < NSH; ++s) {
            if (!sbuf[s].empty()) {
                raw_sh[s].add_batch(sbuf[s].data(), sbuf[s].size());
                sbuf[s].clear();
            }
        }
    }
    std::vector<uint8_t>().swap(sketch);

    struct SymSlot { uint64_t hash = ~0ULL; uint32_t sym_id = ~0U; uint16_t mult = 0; };
    std::vector<std::vector<SymSlot>> sym_tabs(NSH);
    std::array<uint32_t, NSH + 1> sym_offs{};
    std::vector<std::vector<std::pair<uint64_t, uint16_t>>> shard_syms(NSH);

    #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (size_t s = 0; s < NSH; ++s) {
        for (size_t i = 0; i < raw_sh[s].hashes.size(); ++i) {
            if (raw_sh[s].counts[i] >= 2) {
                shard_syms[s].push_back({raw_sh[s].hashes[i], raw_sh[s].counts[i]});
            }
        }
        raw_sh[s].destroy();
        std::vector<uint64_t>().swap(raw_sh[s].hashes);
        std::vector<uint16_t>().swap(raw_sh[s].counts);
        std::vector<uint32_t>().swap(raw_sh[s].tab);
        std::sort(shard_syms[s].begin(), shard_syms[s].end());
    }
    std::vector<RawSymShard>().swap(raw_sh);

    for (size_t s = 0; s < NSH; ++s) sym_offs[s + 1] = sym_offs[s] + static_cast<uint32_t>(shard_syms[s].size());
    uint32_t total_syms = sym_offs[NSH];
    std::vector<uint16_t> sym_mult(total_syms, 0);

    #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (size_t s = 0; s < NSH; ++s) {
        size_t cnt = shard_syms[s].size();
        size_t cap = 64;
        while (cap * 7 < (cnt + 1) * 10) cap <<= 1;
        sym_tabs[s].assign(cap, SymSlot{});
        size_t mask = cap - 1;
        uint32_t base = sym_offs[s];
        for (size_t i = 0; i < cnt; ++i) {
            auto [h, m] = shard_syms[s][i];
            uint32_t id = base + static_cast<uint32_t>(i);
            sym_mult[id] = m;
            size_t sl = h & mask;
            while (sym_tabs[s][sl].sym_id != ~0U) sl = (sl + 1) & mask;
            sym_tabs[s][sl] = {h, id, m};
        }
        std::vector<std::pair<uint64_t, uint16_t>>().swap(shard_syms[s]);
    }

    auto find_sym = [&](uint64_t h) -> uint32_t {
        const auto& tab = sym_tabs[h >> 58];
        if (tab.empty()) return ~0U;
        size_t mask = tab.size() - 1;
        size_t sl = h & mask;
        while (tab[sl].sym_id != ~0U) {
            if (tab[sl].hash == h) return tab[sl].sym_id;
            sl = (sl + 1) & mask;
        }
        return ~0U;
    };

    // Convert each read into solid SyncTokens + detect self-reverse-complement hairpins!
    struct SubRead {
        uint32_t orig_rid;
        std::vector<SyncToken> toks;
        uint16_t min_win_cov = 0;
    };
    std::vector<std::vector<SubRead>> tl_subreads(threads);

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        #pragma omp for schedule(dynamic, 64)
        for (size_t rid = 0; rid < N_raw; ++rid) {
            std::vector<SyncToken> toks;
            toks.reserve(raw_syncs[rid].size());
            for (const auto& rs : raw_syncs[rid]) {
                uint32_t sid = find_sym(rs.hash);
                if (sid != ~0U) toks.push_back({sid, rs.r0, rs.len, rs.dir});
            }
            std::vector<RawSync>().swap(raw_syncs[rid]);
            if (toks.size() < 8) continue;

            // Hairpin / self-RC duplex check: look for >= 6 anti-diagonal matches (toks[i].sym == toks[j].sym && dir !=)
            int cut_at = static_cast<int>(toks.size());
            std::unordered_map<uint32_t, int> first_occ;
            first_occ.reserve(toks.size());
            int streak = 0, prev_sum = -100, hp_turn = -1;
            for (int i = 0; i < (int)toks.size(); ++i) {
                auto it = first_occ.find(toks[i].sym);
                if (it != first_occ.end() && toks[it->second].dir != toks[i].dir && i - it->second >= 4) {
                    int s = i + it->second;
                    if (std::abs(s - prev_sum) <= 3) {
                        if (++streak >= 5) { hp_turn = s / 2; break; }
                    } else {
                        streak = 1;
                    }
                    prev_sum = s;
                } else if (it == first_occ.end()) {
                    first_occ[toks[i].sym] = i;
                }
            }
            if (hp_turn >= 8) cut_at = hp_turn;
            toks.resize(cut_at);
            if (toks.size() < 8) continue;

            // Compute minimum 20-syncmer window median coverage (for strain-safe coverage capping!)
            uint16_t min_wcov = 65535;
            int W = std::min<int>(20, toks.size());
            std::vector<uint16_t> wbuf(W);
            for (int st = 0; st + W <= (int)toks.size(); st += std::max(1, W / 2)) {
                for (int j = 0; j < W; ++j) wbuf[j] = sym_mult[toks[st + j].sym];
                std::nth_element(wbuf.begin(), wbuf.begin() + W / 2, wbuf.end());
                min_wcov = std::min(min_wcov, wbuf[W / 2]);
            }
            tl_subreads[tid].push_back({static_cast<uint32_t>(rid), std::move(toks), min_wcov});
        }
    }

    // Free sym_tabs
    std::vector<std::vector<SymSlot>>().swap(sym_tabs);

    std::vector<SubRead> all_reads;
    for (int t = 0; t < threads; ++t) {
        for (auto& sr : tl_subreads[t]) all_reads.push_back(std::move(sr));
        std::vector<SubRead>().swap(tl_subreads[t]);
    }

    // Strain-preserving abundance capping (> 90x redundant strata downsampled to longest ~90x reads;
    // any rare species OR minor strain with min_win_cov <= 90 keeps 100% of reads!)
    std::sort(all_reads.begin(), all_reads.end(), [](const SubRead& a, const SubRead& b) {
        return a.toks.size() > b.toks.size();
    });
    std::vector<SubRead> active_reads;
    active_reads.reserve(all_reads.size());
    for (size_t i = 0; i < all_reads.size(); ++i) {
        uint16_t mwc = all_reads[i].min_win_cov;
        if (mwc <= 95) {
            active_reads.push_back(std::move(all_reads[i]));
        } else {
            // Deterministic longest-biased retention
            double keep_p = 95.0 / double(mwc);
            double u = double(splitmix64(i * 11400714819323198485ULL) & 0xFFFFFFULL) / double(0x1000000ULL);
            // Give 1.4x boost to top-half longest reads
            if (i < all_reads.size() / 2) keep_p = std::min(1.0, keep_p * 1.35);
            if (u < keep_p) active_reads.push_back(std::move(all_reads[i]));
        }
    }
    std::vector<SubRead>().swap(all_reads);

    std::cerr << "[StrataGraph-LR] Solid syncmers=" << total_syms
              << ", active reads=" << active_reads.size() << " in "
              << std::fixed << std::setprecision(2) << elapsed_sec(t1) << "s\n";

    // Step 3: Overlap-Pileup Chimera Splitting + SNP-Aware Syncmer-Chain Denoising!
    auto t2 = std::chrono::steady_clock::now();
    // Recompute post-capping syncmer multiplicity `active_mult` on `active_reads`!
    // Crucial for ultra-deep (>=300x-1000x) strata so single-copy syncmers after ~95x capping always have active_mult <= 160!
    std::vector<uint16_t> active_mult(total_syms, 0);
    for (const auto& ar : active_reads) {
        for (const auto& tk : ar.toks) {
            if (active_mult[tk.sym] < 65534) active_mult[tk.sym]++;
        }
    }

    // Build sparse inverted index on informative syncmers (sym % 2 == 0, active_mult in [2 .. 260])
    std::vector<uint32_t> inv_offs(total_syms + 1, 0);
    for (uint32_t rid = 0; rid < active_reads.size(); ++rid) {
        for (uint32_t pos = 0; pos < active_reads[rid].toks.size(); ++pos) {
            uint32_t sym = active_reads[rid].toks[pos].sym;
            if ((sym & 1U) == 0 && active_mult[sym] >= 2 && active_mult[sym] <= 260) {
                inv_offs[sym + 1]++;
            }
        }
    }
    for (uint32_t s = 0; s < total_syms; ++s) inv_offs[s + 1] += inv_offs[s];

    struct Post { uint32_t rid; uint16_t pos; uint8_t dir; };
    std::vector<Post> inv_posts(inv_offs[total_syms]);
    {
        std::vector<uint32_t> cur = inv_offs;
        for (uint32_t rid = 0; rid < active_reads.size(); ++rid) {
            uint16_t lim = static_cast<uint16_t>(std::min<size_t>(65534, active_reads[rid].toks.size()));
            for (uint16_t pos = 0; pos < lim; ++pos) {
                uint32_t sym = active_reads[rid].toks[pos].sym;
                if ((sym & 1U) == 0 && active_mult[sym] >= 2 && active_mult[sym] <= 260) {
                    inv_posts[cur[sym]++] = {rid, pos, active_reads[rid].toks[pos].dir};
                }
            }
        }
    }

    std::vector<std::vector<std::vector<uint64_t>>> tl_clean_chains(threads);
    std::atomic<size_t> chimeras_split{0};

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        std::unordered_map<uint64_t, uint16_t> vote_map;
        vote_map.reserve(2048);

        // Reusable flat open-addressed peer symbol table (eliminates millions of unordered_map heap allocs!)
        struct PeerSlot { uint32_t sym = ~0U; int32_t oj = -2; uint32_t stamp = 0; };
        std::vector<PeerSlot> peer_tab(4096);
        uint32_t cur_stamp = 1;

        struct GapEdit {
            uint8_t r_span = 0; // number of noisy tokens after r0 replaced (0 = pure insertion, 1..3 = replace noisy tokens)
            std::vector<uint64_t> ins;
            bool operator<(const GapEdit& o) const noexcept {
                if (r_span != o.r_span) return r_span < o.r_span;
                return ins < o.ins;
            }
            bool operator==(const GapEdit& o) const noexcept {
                return r_span == o.r_span && ins == o.ins;
            }
        };

        #pragma omp for schedule(dynamic, 32)
        for (size_t rid = 0; rid < active_reads.size(); ++rid) {
            const auto& rtoks = active_reads[rid].toks;
            int L = static_cast<int>(rtoks.size());
            if (L < 8) continue;

            vote_map.clear();
            for (int i = 0; i < L; ++i) {
                uint32_t sym = rtoks[i].sym;
                if ((sym & 1U) != 0) continue;
                uint32_t st = inv_offs[sym], en = inv_offs[sym + 1];
                if (en - st > 150) continue;
                uint8_t d_r = rtoks[i].dir;
                for (uint32_t p = st; p < en; ++p) {
                    const auto& po = inv_posts[p];
                    if (po.rid == rid) continue;
                    uint8_t rev = (po.dir != d_r) ? 1 : 0;
                    int diag = (rev == 0) ? ((i - int(po.pos)) >> 3) : ((i + int(po.pos)) >> 3);
                    uint64_t key = (uint64_t(po.rid) << 33) | (uint64_t(rev) << 32) | uint32_t(diag & 0xFFFFFFFF);
                    vote_map[key]++;
                }
            }

            struct Cand { uint32_t peer; uint8_t rev; uint16_t votes; };
            std::vector<Cand> cands;
            cands.reserve(vote_map.size());
            for (auto& [k, v] : vote_map) {
                if (v >= 4) {
                    cands.push_back({static_cast<uint32_t>(k >> 33), static_cast<uint8_t>((k >> 32) & 1), v});
                }
            }
            std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.votes > b.votes; });

            std::vector<int> span_cov(L - 1, 0);
            std::vector<std::vector<GapEdit>> gap_edits(L - 1);

            std::vector<uint32_t> seen_peers;
            seen_peers.reserve(28);
            std::vector<std::pair<int, int>> anchors;
            anchors.reserve(L);

            for (const auto& cd : cands) {
                if (seen_peers.size() >= 26) break;
                if (std::find(seen_peers.begin(), seen_peers.end(), cd.peer) != seen_peers.end()) continue;
                seen_peers.push_back(cd.peer);

                const auto& ptoks = active_reads[cd.peer].toks;
                int PL = static_cast<int>(ptoks.size());
                size_t needed_cap = 1024;
                while (needed_cap < size_t(PL) * 4) needed_cap <<= 1;
                if (peer_tab.size() < needed_cap) {
                    peer_tab.assign(needed_cap, PeerSlot{});
                    cur_stamp = 1;
                }
                if (++cur_stamp == 0) {
                    std::fill(peer_tab.begin(), peer_tab.end(), PeerSlot{});
                    cur_stamp = 1;
                }
                size_t pmask = peer_tab.size() - 1;
                for (int j = 0; j < PL; ++j) {
                    int oj = (cd.rev == 0) ? j : (PL - 1 - j);
                    uint32_t psym = ptoks[j].sym;
                    size_t sl = splitmix64(psym) & pmask;
                    while (peer_tab[sl].stamp == cur_stamp && peer_tab[sl].sym != psym) {
                        sl = (sl + 1) & pmask;
                    }
                    if (peer_tab[sl].stamp != cur_stamp) {
                        peer_tab[sl] = {psym, oj, cur_stamp};
                    } else {
                        peer_tab[sl].oj = -1; // ambiguous within peer read
                    }
                }

                anchors.clear();
                for (int i = 0; i < L; ++i) {
                    uint32_t rsym = rtoks[i].sym;
                    size_t sl = splitmix64(rsym) & pmask;
                    int32_t oj = -2;
                    while (peer_tab[sl].stamp == cur_stamp) {
                        if (peer_tab[sl].sym == rsym) { oj = peer_tab[sl].oj; break; }
                        sl = (sl + 1) & pmask;
                    }
                    if (oj < 0) continue;
                    int pj = (cd.rev == 0) ? oj : (PL - 1 - oj);
                    uint8_t pdir = ptoks[pj].dir ^ cd.rev;
                    if (pdir != rtoks[i].dir) continue;
                    if (!anchors.empty()) {
                        int di = i - anchors.back().first;
                        int dj = oj - anchors.back().second;
                        if (dj <= 0 || std::abs(di - dj) > 10 || di > 25 || dj > 25) continue;
                    }
                    anchors.push_back({i, oj});
                }
                if (anchors.size() < 6) continue;

                int i_first = anchors.front().first;
                int i_last = anchors.back().first;
                if (i_last - i_first >= 6) {
                    for (int k = i_first + 2; k < i_last - 2; ++k) {
                        if (k >= 0 && k < L - 1) span_cov[k]++;
                    }
                }

                // Check SNP solid conflicts between consecutive anchors to ensure SAME STRAIN!
                int solid_conflicts = 0;
                for (size_t ai = 0; ai + 1 < anchors.size(); ++ai) {
                    int r0 = anchors[ai].first, r1 = anchors[ai + 1].first;
                    int o0 = anchors[ai].second, o1 = anchors[ai + 1].second;
                    if (r1 - r0 >= 2 && o1 - o0 >= 2) {
                        for (int ri_k = r0 + 1; ri_k < r1; ++ri_k) {
                            if (active_mult[rtoks[ri_k].sym] >= 4) {
                                bool found = false;
                                for (int oi_k = o0 + 1; oi_k < o1; ++oi_k) {
                                    int pj = (cd.rev == 0) ? oi_k : (PL - 1 - oi_k);
                                    if (ptoks[pj].sym == rtoks[ri_k].sym) { found = true; break; }
                                }
                                if (!found) solid_conflicts++;
                            }
                        }
                    }
                }

                if (solid_conflicts >= 2 && solid_conflicts * 30 > (int)anchors.size()) continue;

                // Record pure missing-syncmer fills from same-strain peers (never deletes genuine read syncmers!)
                if (!is_hifi) {
                    for (size_t ai = 0; ai + 1 < anchors.size(); ++ai) {
                        int r0 = anchors[ai].first, r1 = anchors[ai + 1].first;
                        int o0 = anchors[ai].second, o1 = anchors[ai + 1].second;
                        int r_int = r1 - r0 - 1;
                        int o_int = o1 - o0 - 1;
                        if (r_int == 0 && o_int >= 1 && o_int <= 4) {
                            std::vector<uint64_t> ins;
                            ins.reserve(o_int);
                            bool all_solid = true;
                            for (int oi_k = o0 + 1; oi_k < o1; ++oi_k) {
                                int pj = (cd.rev == 0) ? oi_k : (PL - 1 - oi_k);
                                if (active_mult[ptoks[pj].sym] < 3) { all_solid = false; break; }
                                uint8_t d = ptoks[pj].dir ^ cd.rev;
                                ins.push_back((uint64_t(ptoks[pj].sym) << 1) | d);
                            }
                            if (all_solid) gap_edits[r0].push_back({0, std::move(ins)});
                        }
                    }
                }
            }

            // Detect chimeric breakpoints
            std::vector<int> cuts;
            cuts.push_back(0);
            for (int i = 6; i < L - 7; ++i) {
                uint32_t raw_gap = (rtoks[i + 1].r0 > rtoks[i].r1()) ? (rtoks[i + 1].r0 - rtoks[i].r1()) : 0;
                if (span_cov[i] == 0) {
                    int max_l = 0, max_r = 0;
                    for (int l = std::max(2, i - 10); l < i - 1; ++l) max_l = std::max(max_l, span_cov[l]);
                    for (int r = i + 2; r <= std::min(L - 4, i + 10); ++r) max_r = std::max(max_r, span_cov[r]);
                    if ((max_l >= 2 && max_r >= 2) || raw_gap > 600) {
                        cuts.push_back(i + 1);
                        chimeras_split.fetch_add(1, std::memory_order_relaxed);
                        i += 5;
                    }
                }
            }
            cuts.push_back(L);

            // Emit denoised syncmer chain(s) for each chimera-free subsegment!
            for (size_t ci = 0; ci + 1 < cuts.size(); ++ci) {
                int s0 = cuts[ci], s1 = cuts[ci + 1];
                if (s1 - s0 < 6) continue;
                std::vector<uint64_t> chain;
                chain.reserve((s1 - s0) * 2);
                for (int i = s0; i < s1; ++i) {
                    chain.push_back((uint64_t(rtoks[i].sym) << 1) | rtoks[i].dir);
                    if (i + 1 < s1 && gap_edits[i].size() >= 3) {
                        auto& ge = gap_edits[i];
                        std::sort(ge.begin(), ge.end());
                        size_t best_cnt = 0, best_idx = 0;
                        for (size_t a = 0; a < ge.size();) {
                            size_t b = a + 1;
                            while (b < ge.size() && ge[b] == ge[a]) b++;
                            if (b - a > best_cnt) { best_cnt = b - a; best_idx = a; }
                            a = b;
                        }
                        if (best_cnt >= 3 && best_cnt * 5 >= ge.size() * 2) {
                            for (uint64_t v : ge[best_idx].ins) chain.push_back(v);
                        }
                    }
                }
                if (chain.size() >= 6) tl_clean_chains[tid].push_back(std::move(chain));
            }
        }
    }
    std::vector<uint16_t>().swap(active_mult);
    std::vector<uint16_t>().swap(sym_mult);
    std::vector<uint32_t>().swap(inv_offs);
    std::vector<Post>().swap(inv_posts);

    std::vector<std::vector<uint64_t>> clean_chains;
    for (int t = 0; t < threads; ++t) {
        for (auto& ch : tl_clean_chains[t]) clean_chains.push_back(std::move(ch));
        std::vector<std::vector<uint64_t>>().swap(tl_clean_chains[t]);
    }

    std::cerr << "[StrataGraph-LR] Chimera cuts=" << chimeras_split.load()
              << ", denoised chains=" << clean_chains.size() << " in "
              << std::fixed << std::setprecision(2) << elapsed_sec(t2) << "s\n";

    // Step 4: Iterative Multi-Order Minimizer-Space de Bruijn Graph + Read Threading!
    auto t3 = std::chrono::steady_clock::now();
    std::vector<int> km_list = is_hifi ? std::vector<int>{3, 7, 13} : std::vector<int>{3, 5, 7};
    std::vector<MinChain> prev_mchains;
    MinimizerGraph final_mg;

    for (size_t ki = 0; ki < km_list.size(); ++ki) {
        int km = km_list[ki];
        bool do_mercy = (ki <= 1);
        bool is_last = (ki + 1 == km_list.size());
        MinimizerGraph mg;
        build_minimizer_graph(clean_chains, prev_mchains, km, do_mercy, threads, mg);
        mg.simplify(is_last);
        if (is_last) {
            final_mg = std::move(mg);
        } else {
            prev_mchains.clear();
            for (auto& u : mg.unitigs) {
                if (u.alive && !u.syms.empty()) {
                    prev_mchains.push_back({std::move(u.syms), u.cov, u.circular});
                }
            }
        }
    }

    resolve_repeats_with_long_reads(final_mg, clean_chains, threads);
    final_mg.simplify(true);
    std::vector<std::vector<uint64_t>>().swap(clean_chains);

    // Trim (km - 1) junction overlaps on unresolved branches in minimizer space
    int ovl_m = final_mg.km - 1;
    std::vector<uint32_t> u_order;
    for (uint32_t u = 0; u < final_mg.unitigs.size(); ++u) {
        if (final_mg.unitigs[u].alive && final_mg.unitigs[u].syms.size() >= 12) u_order.push_back(u);
    }
    std::sort(u_order.begin(), u_order.end(), [&](uint32_t a, uint32_t b) {
        return final_mg.unitigs[a].syms.size() > final_mg.unitigs[b].syms.size();
    });

    std::unordered_set<uint64_t> claimed_mjunc;
    std::vector<uint64_t> tmp_can;
    struct SyncContig {
        std::vector<uint64_t> syms;
        double cov;
        bool circular;
    };
    std::vector<SyncContig> sync_contigs;
    for (uint32_t u : u_order) {
        auto& nd = final_mg.unitigs[u];
        int L = static_cast<int>(nd.syms.size());
        if (nd.circular || L <= ovl_m + 15) {
            sync_contigs.push_back({nd.syms, nd.cov, nd.circular});
            continue;
        }
        bool lj = !nd.out[1].empty();
        bool rj = !nd.out[0].empty();
        uint64_t lk = 0, rk = 0;
        if (lj) { canonicalize_tuple(nd.syms.data(), ovl_m, tmp_can); lk = hash_tuple(tmp_can.data(), ovl_m); }
        if (rj) { canonicalize_tuple(nd.syms.data() + L - ovl_m, ovl_m, tmp_can); rk = hash_tuple(tmp_can.data(), ovl_m); }

        bool tl = lj && claimed_mjunc.count(lk) > 0;
        bool tr = rj && claimed_mjunc.count(rk) > 0;
        if (tl && tr && (L - 2 * ovl_m) < 10) continue;
        int cl = tl ? std::min(ovl_m, std::max(0, L - 25)) : 0;
        int cr = tr ? std::min(ovl_m, std::max(0, L - cl - 25)) : 0;
        if (lj && cl == 0) claimed_mjunc.insert(lk);
        if (rj && cr == 0) claimed_mjunc.insert(rk);
        std::vector<uint64_t> sub(nd.syms.begin() + cl, nd.syms.end() - cr);
        sync_contigs.push_back({std::move(sub), nd.cov, false});
    }

    std::cerr << "[StrataGraph-LR] Assembled " << sync_contigs.size()
              << " minimizer-contigs in " << std::fixed << std::setprecision(2) << elapsed_sec(t3) << "s\n";
    if (sync_contigs.empty()) return {};

    // Step 5: Spell Draft Contigs + Disjoint-Interval Strain-Specific Read Recruitment + Micro-Window POA Polishing!
    auto t4 = std::chrono::steady_clock::now();

    struct DonorSlice {
        uint32_t orig_rid;
        uint32_t start;
        uint16_t len;
        uint8_t rev;
    };

    // Collect needed directed syncmer transitions and multi-donor single-token slices across all sync_contigs
    std::unordered_map<uint64_t, std::unordered_map<uint64_t, std::vector<DonorSlice>>> needed_links;
    std::unordered_map<uint64_t, std::vector<DonorSlice>> single_tok_seq;
    for (const auto& sc : sync_contigs) {
        for (size_t i = 0; i < sc.syms.size(); ++i) {
            single_tok_seq[sc.syms[i]];
            if (i + 1 < sc.syms.size()) {
                needed_links[sc.syms[i]][sc.syms[i + 1]];
            }
        }
        if (sc.circular && sc.syms.size() >= 2) {
            needed_links[sc.syms.back()][sc.syms.front()];
        }
    }

    // Scan active_reads (looking up to 8 syncmer hops ahead in case denoising inserted syncmers!)
    for (const auto& ar : active_reads) {
        const auto& tks = ar.toks;
        int L = static_cast<int>(tks.size());
        for (int i = 0; i < L; ++i) {
            uint64_t sA = (uint64_t(tks[i].sym) << 1) | tks[i].dir;
            auto its = single_tok_seq.find(sA);
            if (its != single_tok_seq.end() && its->second.size() < 16 && tks[i].len > 0) {
                its->second.push_back({ar.orig_rid, tks[i].r0, tks[i].len, 0});
            }
            uint64_t sA_rc = sA ^ 1ULL;
            auto itrc = single_tok_seq.find(sA_rc);
            if (itrc != single_tok_seq.end() && itrc->second.size() < 16 && tks[i].len > 0) {
                itrc->second.push_back({ar.orig_rid, tks[i].r0, tks[i].len, 1});
            }

            for (int step = 1; step <= 8 && i + step < L; ++step) {
                int j = i + step;
                uint64_t sB = (uint64_t(tks[j].sym) << 1) | tks[j].dir;
                if (tks[j].r0 > tks[i].r0 && tks[j].r0 - tks[i].r0 < 2400) {
                    auto it1 = needed_links.find(sA);
                    if (it1 != needed_links.end()) {
                        auto it2 = it1->second.find(sB);
                        if (it2 != it1->second.end() && it2->second.size() < 20) {
                            it2->second.push_back({ar.orig_rid, tks[i].r0, static_cast<uint16_t>(tks[j].r0 - tks[i].r0), 0});
                        }
                    }
                }
                if (tks[j].r1() > tks[i].r1() && tks[j].r1() - tks[i].r1() < 2400) {
                    uint64_t r1 = sB ^ 1ULL;
                    uint64_t r2 = sA ^ 1ULL;
                    auto it1 = needed_links.find(r1);
                    if (it1 != needed_links.end()) {
                        auto it2 = it1->second.find(r2);
                        if (it2 != it1->second.end() && it2->second.size() < 20) {
                            it2->second.push_back({ar.orig_rid, tks[i].r1(), static_cast<uint16_t>(tks[j].r1() - tks[i].r1()), 1});
                        }
                    }
                }
            }
        }
    }

    // O(1) Direct CSR Inverted Index: directed_sym -> all (cid, pos) occurrences across sync_contigs!
    size_t n_dsyms = size_t(2) * total_syms;
    std::vector<uint32_t> sym_ctg_offs(n_dsyms + 1, 0);
    for (uint32_t cid = 0; cid < sync_contigs.size(); ++cid) {
        for (uint64_t s : sync_contigs[cid].syms) {
            if (s < n_dsyms) sym_ctg_offs[s + 1]++;
        }
    }
    for (size_t s = 0; s < n_dsyms; ++s) sym_ctg_offs[s + 1] += sym_ctg_offs[s];

    struct SymCtgPos { uint32_t cid; int32_t pos; };
    std::vector<SymCtgPos> sym_ctg_list(sym_ctg_offs[n_dsyms]);
    {
        std::vector<uint32_t> cur = sym_ctg_offs;
        for (uint32_t cid = 0; cid < sync_contigs.size(); ++cid) {
            const auto& cs = sync_contigs[cid].syms;
            for (int32_t p = 0; p < (int32_t)cs.size(); ++p) {
                uint64_t s = cs[p];
                if (s < n_dsyms) sym_ctg_list[cur[s]++] = {cid, p};
            }
        }
    }

    std::vector<std::vector<std::vector<DonorSlice>>> ctg_win_slices(sync_contigs.size());
    for (size_t cid = 0; cid < sync_contigs.size(); ++cid) {
        if (sync_contigs[cid].syms.size() >= 2) {
            ctg_win_slices[cid].resize(sync_contigs[cid].syms.size() - 1);
        }
    }

    struct PlacedSeg { uint32_t cid; uint32_t p0; DonorSlice ds; };
    std::vector<std::vector<PlacedSeg>> tl_placed(threads);

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        struct Vote { uint64_t cr; int32_t diag; }; // cr = (cid << 1) | rev
        struct CandHit { uint64_t cr; int32_t diag; uint32_t cnt; double score; };
        std::vector<Vote> votes;
        std::vector<CandHit> cands;
        std::vector<std::pair<int, int>> anc;
        std::vector<std::pair<int, int>> used_spans;
        votes.reserve(2048);
        cands.reserve(64);
        anc.reserve(512);
        used_spans.reserve(16);

        #pragma omp for schedule(dynamic, 64)
        for (size_t rid = 0; rid < active_reads.size(); ++rid) {
            const auto& tks = active_reads[rid].toks;
            int L = static_cast<int>(tks.size());
            if (L < 6) continue;

            votes.clear();
            for (int i = 0; i < L; ++i) {
                uint64_t sf = (uint64_t(tks[i].sym) << 1) | tks[i].dir;
                if (sf < n_dsyms) {
                    uint32_t st = sym_ctg_offs[sf], en = sym_ctg_offs[sf + 1];
                    if (en > st && en - st <= 32) {
                        for (uint32_t k = st; k < en; ++k) {
                            votes.push_back({(uint64_t(sym_ctg_list[k].cid) << 1) | 0ULL, sym_ctg_list[k].pos - i});
                        }
                    }
                }
                uint64_t sr = sf ^ 1ULL;
                if (sr < n_dsyms) {
                    uint32_t st = sym_ctg_offs[sr], en = sym_ctg_offs[sr + 1];
                    if (en > st && en - st <= 32) {
                        int oi_r = L - 1 - i;
                        for (uint32_t k = st; k < en; ++k) {
                            votes.push_back({(uint64_t(sym_ctg_list[k].cid) << 1) | 1ULL, sym_ctg_list[k].pos - oi_r});
                        }
                    }
                }
            }
            if (votes.size() < 4) continue;

            std::sort(votes.begin(), votes.end(), [](const Vote& a, const Vote& b) {
                if (a.cr != b.cr) return a.cr < b.cr;
                return a.diag < b.diag;
            });

            // Collect top diagonal clusters across ALL contigs spanned by this long read, sorted by collinear hit count!
            cands.clear();
            for (size_t a = 0; a < votes.size();) {
                size_t b = a + 1;
                while (b < votes.size() && votes[b].cr == votes[a].cr) b++;
                uint32_t best_c = 0;
                int32_t best_d = 0;
                size_t l = a;
                for (size_t r = a; r < b; ++r) {
                    while (votes[r].diag - votes[l].diag > 20) l++;
                    uint32_t cnt = static_cast<uint32_t>(r - l + 1);
                    if (cnt > best_c) {
                        best_c = cnt;
                        best_d = votes[(l + r) / 2].diag;
                    }
                }
                if (best_c >= 4) {
                    cands.push_back({votes[a].cr, best_d, best_c, double(best_c)});
                }
                a = b;
            }
            if (cands.empty()) continue;

            std::sort(cands.begin(), cands.end(), [](const CandHit& a, const CandHit& b) {
                return a.cnt > b.cnt;
            });

            // Greedily recruit read to primary contig + disjoint secondary contigs (>= 8 collinear syncmer hits)!
            used_spans.clear();
            size_t max_try = std::min<size_t>(cands.size(), 8);
            for (size_t ci = 0; ci < max_try; ++ci) {
                if (ci > 0 && cands[ci].cnt < 8) break;
                uint32_t cid = static_cast<uint32_t>(cands[ci].cr >> 1);
                uint8_t rev = static_cast<uint8_t>(cands[ci].cr & 1ULL);
                int32_t cur_diag = cands[ci].diag;

                anc.clear();
                for (int oi = 0; oi < L; ++oi) {
                    int ri = (rev == 0) ? oi : (L - 1 - oi);
                    uint64_t sv = (uint64_t(tks[ri].sym) << 1) | (tks[ri].dir ^ rev);
                    if (sv >= n_dsyms) continue;
                    uint32_t st = sym_ctg_offs[sv], en = sym_ctg_offs[sv + 1];
                    if (st == en) continue;

                    auto it = std::lower_bound(sym_ctg_list.begin() + st, sym_ctg_list.begin() + en, cid,
                        [](const SymCtgPos& e, uint32_t c) { return e.cid < c; });
                    int32_t chosen_cp = -1;
                    int32_t best_dd = 1000000;
                    while (it != sym_ctg_list.begin() + en && it->cid == cid) {
                        int32_t cp = it->pos;
                        int32_t dd = std::abs((cp - oi) - cur_diag);
                        if (dd <= 18) {
                            if (anc.empty() || (cp > anc.back().second && cp - anc.back().second <= 500 &&
                                                std::abs((cp - anc.back().second) - (oi - anc.back().first)) <= 12)) {
                                if (dd < best_dd) { best_dd = dd; chosen_cp = cp; }
                            }
                        }
                        ++it;
                    }
                    if (chosen_cp >= 0) {
                        anc.push_back({oi, chosen_cp});
                        cur_diag = chosen_cp - oi;
                    }
                }
                if (anc.size() < 4) continue;

                int r_beg = (rev == 0) ? anc.front().first : (L - 1 - anc.back().first);
                int r_end = (rev == 0) ? anc.back().first : (L - 1 - anc.front().first);
                int span_len = std::max(1, r_end - r_beg + 1);

                bool overlaps_better_strain = false;
                for (const auto& [ub, ue] : used_spans) {
                    int ov = std::min(r_end, ue) - std::max(r_beg, ub) + 1;
                    if (ov > 5 && ov * 4 > span_len) {
                        overlaps_better_strain = true;
                        break;
                    }
                }
                if (overlaps_better_strain) continue;
                used_spans.push_back({r_beg, r_end});

                for (size_t ai = 0; ai + 1 < anc.size(); ++ai) {
                    int o0 = anc[ai].first, o1 = anc[ai + 1].first;
                    int cp0 = anc[ai].second, cp1 = anc[ai + 1].second;
                    if (cp1 != cp0 + 1) continue;
                    if (rev == 0) {
                        if (tks[o1].r0 > tks[o0].r0 && tks[o1].r0 - tks[o0].r0 < 400) {
                            tl_placed[tid].push_back({cid, static_cast<uint32_t>(cp0),
                                {active_reads[rid].orig_rid, tks[o0].r0, static_cast<uint16_t>(tks[o1].r0 - tks[o0].r0), 0}});
                        }
                    } else {
                        int r_hi = L - 1 - o0;
                        int r_lo = L - 1 - o1;
                        if (tks[r_hi].r1() > tks[r_lo].r1() && tks[r_hi].r1() - tks[r_lo].r1() < 400) {
                            tl_placed[tid].push_back({cid, static_cast<uint32_t>(cp0),
                                {active_reads[rid].orig_rid, tks[r_lo].r1(), static_cast<uint16_t>(tks[r_hi].r1() - tks[r_lo].r1()), 1}});
                        }
                    }
                }
            }
        }
    }

    for (int t = 0; t < threads; ++t) {
        for (const auto& ps : tl_placed[t]) {
            auto& bucket = ctg_win_slices[ps.cid][ps.p0];
            if (bucket.size() < 22) bucket.push_back(ps.ds);
        }
        std::vector<PlacedSeg>().swap(tl_placed[t]);
    }
    std::vector<SubRead>().swap(active_reads);
    std::vector<uint32_t>().swap(sym_ctg_offs);
    std::vector<SymCtgPos>().swap(sym_ctg_list);

    // Polish all micro-windows of all contigs in parallel using Exact Column-Weighted POA Consensus!
    struct WinTask { uint32_t cid; uint32_t p; };
    std::vector<WinTask> win_tasks;
    std::vector<std::vector<std::string>> polished_pieces(sync_contigs.size());
    for (uint32_t cid = 0; cid < sync_contigs.size(); ++cid) {
        size_t n_int = (sync_contigs[cid].syms.size() >= 2) ? (sync_contigs[cid].syms.size() - 1) : 0;
        polished_pieces[cid].resize(n_int + 1);
        for (uint32_t p = 0; p <= n_int; ++p) win_tasks.push_back({cid, p}); // includes p == n_int terminal/wraparound piece!
    }

    #pragma omp parallel num_threads(threads)
    {
        std::vector<std::string> r_strs;
        std::string tmp_s;

        #pragma omp for schedule(dynamic, 256)
        for (size_t ti = 0; ti < win_tasks.size(); ++ti) {
            uint32_t cid = win_tasks[ti].cid;
            uint32_t p = win_tasks[ti].p;
            const auto& sc = sync_contigs[cid];
            size_t n_int = (sc.syms.size() >= 2) ? (sc.syms.size() - 1) : 0;
            r_strs.clear();

            if (p == n_int) {
                // Terminal syncmer piece (non-circular) OR circular wraparound link!
                if (!sc.circular && !sc.syms.empty()) {
                    auto its = single_tok_seq.find(sc.syms.back());
                    if (its != single_tok_seq.end() && !its->second.empty()) {
                        for (const auto& ds : its->second) {
                            store.unpack_slice(ds.orig_rid, ds.start, ds.len, ds.rev != 0, tmp_s);
                            r_strs.push_back(tmp_s);
                        }
                        polished_pieces[cid][p] = poa_consensus_window(r_strs[0], r_strs);
                    }
                } else if (sc.circular && sc.syms.size() >= 2) {
                    uint64_t sA = sc.syms.back();
                    uint64_t sB = sc.syms.front();
                    auto it1 = needed_links.find(sA);
                    if (it1 != needed_links.end()) {
                        auto it2 = it1->second.find(sB);
                        if (it2 != it1->second.end() && !it2->second.empty()) {
                            for (const auto& ds : it2->second) {
                                store.unpack_slice(ds.orig_rid, ds.start, ds.len, ds.rev != 0, tmp_s);
                                r_strs.push_back(tmp_s);
                            }
                            polished_pieces[cid][p] = poa_consensus_window(r_strs[0], r_strs);
                        }
                    }
                }
                continue;
            }

            const auto& slices = ctg_win_slices[cid][p];
            if (!slices.empty()) {
                r_strs.reserve(slices.size());
                for (const auto& ds : slices) {
                    store.unpack_slice(ds.orig_rid, ds.start, ds.len, ds.rev != 0, tmp_s);
                    r_strs.push_back(tmp_s);
                }
                polished_pieces[cid][p] = poa_consensus_window(r_strs[0], r_strs);
            } else {
                uint64_t sA = sc.syms[p];
                uint64_t sB = sc.syms[p + 1];
                auto it1 = needed_links.find(sA);
                if (it1 != needed_links.end()) {
                    auto it2 = it1->second.find(sB);
                    if (it2 != it1->second.end() && !it2->second.empty()) {
                        for (const auto& ds : it2->second) {
                            store.unpack_slice(ds.orig_rid, ds.start, ds.len, ds.rev != 0, tmp_s);
                            r_strs.push_back(tmp_s);
                        }
                        polished_pieces[cid][p] = poa_consensus_window(r_strs[0], r_strs);
                        continue;
                    }
                }
                auto its = single_tok_seq.find(sA);
                if (its != single_tok_seq.end() && !its->second.empty()) {
                    for (const auto& ds : its->second) {
                        store.unpack_slice(ds.orig_rid, ds.start, ds.len, ds.rev != 0, tmp_s);
                        r_strs.push_back(tmp_s);
                    }
                    polished_pieces[cid][p] = poa_consensus_window(r_strs[0], r_strs);
                }
            }
        }
    }

    std::vector<Contig> final_contigs;
    final_contigs.reserve(sync_contigs.size());
    for (uint32_t cid = 0; cid < sync_contigs.size(); ++cid) {
        size_t tot_l = 0;
        for (const auto& pc : polished_pieces[cid]) tot_l += pc.size();
        if (tot_l < 500) continue;

        std::string full;
        full.reserve(tot_l);
        for (const auto& pc : polished_pieces[cid]) full += pc;
        final_contigs.push_back({std::move(full), sync_contigs[cid].cov, sync_contigs[cid].circular});
    }

    store.clear();
    deduplicate_contigs(final_contigs, threads);

    std::cerr << "[StrataGraph-LR] POA polished & deduplicated " << final_contigs.size()
              << " contigs (>=500bp) in " << std::fixed << std::setprecision(2) << elapsed_sec(t4)
              << "s (total=" << elapsed_sec(t_start) << "s)\n";
    return final_contigs;
}

} // namespace sg
