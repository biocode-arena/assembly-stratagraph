# StrataGraph (v0.1.0) — Metagenome Assembler

## Overview & Supported Read Technologies

**StrataGraph** (`v0.1.0`) is an original, self-contained CPU metagenome assembler written in C++20 with OpenMP parallelism (`assemble/src/`). It is designed around abundance-stratified, correctness-first metagenome assembly across uneven microbial communities containing closely related strains and unindexed eukaryotic background DNA.

- **Supported `manifest.tsv` technologies**:
  - **`illumina`**: Paired-end (R1,R2) and single-end short-read metagenomes (e.g., 2x150 / 2x151 bp Illumina).
  - **`ont`**: Recent-chemistry Oxford Nanopore (e.g., R10.4+) long-read metagenomes.
  - **`hifi`**: High-accuracy PacBio HiFi long-read metagenomes.
- **CPU / GPU Execution**: Pure CPU implementation (`g++ -O3 -std=c++20 -fopenmp`). No GPU is required or used. CPU concurrency strictly obeys the `<threads>` argument passed to `run.sh`.
- **Zero External Runtime Dependencies**: Includes an original RFC 1951 / RFC 1952 streaming multi-member Gzip/BGZF inflate reader (`src/fastx_io.hpp`) and requires no external decompression binaries, `zlib` headers, or bioinformatics libraries. All temporary working directories are created strictly inside the current working directory (`./stratagraph_work_$$`) and cleaned up on exit (never touching `/tmp`).

---

## Algorithmic Architecture

### 1. Short-Read Pipeline (`StrataGraph-SR`: `src/sr_assembler.cpp`)

1. **Paired-End Overlap Error Correction, Adapter Stripping & Super-Read Merging**
   - For paired-end Illumina manifests, `R1` is aligned against `RC(R2)` via 10-mer seed-offset voting (`d = i - j`).
   - **3' Read-Through Adapter Trimming**: When fragment length $L_{\text{frag}} < L_1 + L_2$ (`d < 0`), bases extending past the mate's 5' boundary are stripped geometrically as adapter read-through overhangs, supplemented by explicit Illumina TruSeq/Nextera adapter prefix scanning when `R1`/`R2` do not overlap.
   - **Phred-Differential Overlap Correction & Conservative Super-Read Merging**: Within verified mate overlaps (`<= 1/16` mismatch rate, `>= 93.75%` identity), base discrepancies are corrected toward the higher-Phred call when $|\Delta Q| \ge 8$ (or masked to break false error $k$-mers when qualities tie). Pairs with verified overlaps of $\ge 30\text{ bp}$ are merged into contiguous high-quality super-reads (up to ~272 bp on 2x151 bp libraries) so large $k$-mers ($k=81, 105$) and low-depth mercy paths span full short inserts seamlessly.
   - **2-Bit + HQ-Flag In-Memory Read Store**: Reads are packed into 2 bits/base plus a 1-bit `$Q \ge 20$` flag (`3 bits/base` total, <1.1 GiB RAM for 2.7 Gbp of reads).

2. **Streaming Multi-$k$ Compacted Bidirected de Bruijn Graph ($k = 21 \to 33 \to 55 \to 81 \to 105$)**
   - **Fixed-Width Canonical $k$-mer Keys**: Fixed-size `KmerWord<1,2,3,4>` structs (`64, 128, 192, 256` bits) encode odd $k \le 127$ without heap allocation.
   - **Two-Pass Bounded-RAM Counting**: Pass 1 filters singleton sequencing errors via a fixed 256 MiB 2-hash 8-bit saturating Counting Bloom Filter (`count >= 2`). Pass 2 streams solid candidates plus $(k_{\text{next}}-k_{\text{prev}})$ carry-forward unitigs from the previous $k$ through per-thread 64-way L1 hash combiners into 64-shard open-addressed hash tables, keeping peak RSS under ~7.1 GiB at 1 Gbp (~12–14 GiB at 2.7 Gbp).
   - **Low-Abundance HQ Mercy $k$-mer Rescue ($k = 21, 33$)**: Inspired by MEGAHIT's mercy $k$-mers, solid $k$-mers with dead-end graph extremities on low-coverage strata ($\le 14\times$) scan high-quality ($Q \ge 20$) read segments to rescue missing single-coverage bridges (up to 220 bases), substantially boosting genome recovery on $3\times\text{--}6\times$ community members without admitting singleton noise in deep ($50\times\text{--}130\times$) strata.
   - **Bidirected Compaction**: Degree-1 paths are compacted in memory into bidirected unitigs, including closed circular components.

3. **Abundance-Aware Simplification, Paired-End Disentangling & Junction Deduplication**
   - **Iterative Graph Cleaning**: Removes short dead-end tips relative to the competing main branch's local coverage (`<= 12%` of main-branch coverage), strips low-ratio chimeric cross-links (`<= 1/12` of flanking unitig coverage) while protecting genuine low-depth bridges (`had_mercy`), and pops simple bubbles only when the minor allele represents sequencing error (`cov <= 3.5` or `cov <= 9%` of the major allele) or >=99.2% sequence identity — preserving genuine minor strains (`>= 5x` depth, `<= 98.8%` ANI) as distinct contigs.
   - **Conservative Paired-End Repeat Resolution & Dead-End Overlap Stitching**: At final $k=105$, paired-end reads map uniquely to unitig interiors via 31-mer anchors to learn empirical insert size $(\mu, \sigma)$. Short multi-copy repeats (`<= 900 bp`) are resolved only under strict 1-to-1 paired-end bijection (`>= 5` supporting pairs, zero conflicting links $\ge 2$) and consistent flanking coverage; paired dead-end tips across coverage gaps are stitched only when verified by an exact high-identity terminal sequence overlap (`20..104 bp`).
   - **Junction $(k-1)$ Overlap Trimming**: Unresolved branching unitigs share $(k-1)$-bp terminal sequences; StrataGraph assigns each canonical junction $(k-1)$-mer once (prioritizing longer contigs) and trims redundant overlap tails on secondary branches, keeping `duplication_ratio` near `1.002–1.007`.

---

### 2. Long-Read Pipeline (`StrataGraph-LR`: `src/lr_assembler.cpp`)

1. **Homopolymer-Compressed (HPC) Fractional Open Syncmers**
   - Raw long reads are stored in a 2-bit packed `PackedReadStore` (~0.25 bytes/bp, ~4 GiB for 16 Gbp) and run-length compressed in homopolymer space on the fly while tracking exact raw read offsets `(r0, len)`.
   - Canonical **open syncmers** ($k_{\text{hpc}} = 17, s = 11$, minimum $s$-mer at offset $t = 3$ for ONT; $k_{\text{hpc}} = 19, s = 11, t = 4$ for HiFi) are subsampled down to ~1 syncmer per ~19 raw bp via a deterministic hash threshold, providing shift-invariant anchors insensitive to ONT homopolymer length jitter.
   - Syncmer multiplicities are counted across 64 streaming open-addressed hash shards (`count >= 3` solid dictionary) using 16-byte token records.

2. **Hairpin Trimming, Overlap-Pileup Chimera Splitting & Strain-Safe Abundance Capping**
   - **Self-Complement Hairpin Clipping**: Detects reverse-complement diagonal reflections within a read (`>= 6` collinear self-complement syncmers) and retains the longer non-palindromic arm.
   - **Strain-Safe High-Abundance Capping**: Evaluates sliding 16-syncmer window multiplicities per read; reads whose *minimum* window multiplicity exceeds `95x` are ranked by read length and downsampled to `95x` effective depth, bounding graph/consensus runtime on `100x–300x` dominant species while retaining 100% of reads carrying rare species or strain-specific SNPs.
   - **SNP-Aware Syncmer Denoising & Chimera Splitting**: Builds a CSR inverted index over non-repetitive syncmers (`mult <= 150`) to recruit up to 26 overlapping peer reads per read. Peers with conflicting solid syncmers (`mult >= 4`) between shared anchors are rejected as divergent strains; remaining same-strain peers fill 1–4 missing dropout syncmers (`>= 3` agreeing peers, never deleting read syncmers) and expose internal zero-bridge pileup troughs where chimeric ligation reads are split cleanly.

3. **Iterative Multi-Order Minimizer-Space de Bruijn Graph ($k_m = 3 \to 5 \to 7$ ONT; $k_m = 3 \to 7 \to 13$ HiFi)**
   - Constructs a bidirected compacted de Bruijn graph where nodes are canonical $k_m$-tuples of directed syncmers (spanning ~60 bp at $k_m=3$ up to ~135–250 bp at $k_m=7\text{--}13$), carrying forward simplified unitig chains (`max(read_count, prev_cov)`) across orders.
   - **Mercy Syncmer-Bridge Rescue ($k_m = 3, 5$)**: Recovers single-support adjacent/near-adjacent syncmer transitions (`gap <= 7`) bridging dead-end tuples on low-coverage strata (`<= 10x`).
   - **Local Reconvergent Dropout-Edge Pruning**: Identifies syncmer-dropout bypass edges (`wt * 5 <= best_w`) that reconverge onto the dominant outgoing walk within `km + 5` steps and prunes them prior to unitig compaction so rare ONT indel dropouts do not fragment long chromosomes into 1–3 kbp pieces.
   - **Long-Read Repeat Threading**: Threads full denoised read syncmer chains through the final $k_m$ unitig graph to resolve multi-copy repeats (e.g., 5.5 kbp bacterial rRNA operons) whenever flanking single-copy unitig pairs exhibit unambiguous, coverage-consistent bijective read support (`>= 3` spanning reads, `>= 85%` purity).

4. **Disjoint-Interval Strain-Specific Read Recruitment & Parallel POA Consensus Polishing**
   - Maps all active reads back to assembled syncmer-contigs via an $O(1)$ CSR syncmer-to-contig index, ranking candidate `(contig, strand, diagonal)` hits strictly by collinear syncmer support (`cnt`). Each read is recruited to its primary best-matching strain contig plus any non-overlapping secondary contigs (`>= 8` collinear syncmers) spanned by different intervals of the same long read — ensuring `< 3 kbp` contigs flanking repeats receive full polishing depth without cross-strain read stealing.
   - Every inter-syncmer micro-window (`~15–60 bp`, plus circular wraparound links) is polished independently across OpenMP threads using an **exact column-weighted Partial Order Alignment (POA) DAG consensus** (`poa_consensus_window`, affine-like mismatch/indel penalties + heaviest-bundle dynamic programming), followed by parallel 21-mer minimizer containment deduplication (`>= 92%` shared 21-mer sketch hits) to suppress short redundant haplotig/overlap fragments.

---

## Exact Build & Execution Commands

```bash
# 1. Compile StrataGraph (creates assemble/bin/stratagraph)
./assemble/build.sh

# 2. Run StrataGraph on any benchmark or development manifest (8 CPU threads)
./assemble/run.sh ../dev/mini/manifest.tsv mini_contigs.fa 8
```

During development, the exact staged test commands executed from `work/` were:
```bash
rm -rf stage_test/assemble && mkdir -p stage_test && cp -r assemble stage_test/assemble
./stage_test/assemble/build.sh

/usr/bin/time -v ./stage_test/assemble/run.sh ../dev/mini/manifest.tsv stage_test/mini_v06.fa 8
/usr/bin/time -v ./stage_test/assemble/run.sh dev_sets/sr_strains/manifest.tsv stage_test/sr_strains_v06.fa 8
/usr/bin/time -v ./stage_test/assemble/run.sh dev_sets/ont_strains/manifest.tsv stage_test/ont_v07.fa 8
```

---

## Measured Development Benchmarks & Honest Tradeoffs

Because MetaQUAST is absent in the development sandbox, local assembly accuracy during development was measured with a standalone C++20 reference mapper (`dev_tools/fast_eval.cpp`, kept outside `assemble/`) implementing unique 23-mer minimizer chaining, exact base-level alignment error counting, `> 1 kbp` misassembly breakpoint detection, and the exact `asm_accuracy` formula from `../score.py` on contigs $\ge 500\text{ bp}$. Two additional local stress datasets (`dev_sets/sr_strains/` and `dev_sets/ont_strains/`, kept outside `assemble/`) were simulated from the supplied `../dev/mini/refs/` genomes (`31.11 Mbp` across 8 closed bacterial references plus a mutated 98.5%-ANI second *E. coli* strain and a 1.5 Mbp unindexed eukaryotic decoy).

### Measured Results (8 CPU Threads, No GPU)

| Dataset | Tech & Size | Wall Time | Peak RSS | Contigs ($\ge 500\text{ bp}$) | Genome Fraction | Misassemblies (`/Mbp`) | Dup. Ratio | Mismatches+Indels `/100 kbp` | Median NGA50 | Local `asm_accuracy` |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `../dev/mini/manifest.tsv` *(supplied wet-lab mock, ~3.2x–10x)* | `illumina` (0.20 Gbp, 2x150) | **69.1 s** | **5.61 GiB** | 19,619 (20.07 Mbp) | 63.85% | 27 (`1.35/Mbp`) | 1.0069 | 33.08 | 1,080 bp | **0.5500** |
| `dev_sets/sr_strains/` *(staggered 4.2x–130x + 2 E. coli strains + decoy)* | `illumina` (0.995 Gbp, 2x151) | **205.2 s** | **7.08 GiB** | 7,515 (28.52 Mbp) | 91.43% | 12 (`0.42/Mbp`) | 1.0018 | 6.54 | 11,119 bp | **0.8731** |
| `dev_sets/ont_strains/` *(staggered 5.5x–120x, chimeras, hairpins, 2 strains + decoy)* | `ont` (0.737 Gbp, R10.4-like) | **97.8 s** | **5.44 GiB** | 14,035 (28.37 Mbp) | 84.07% | 4 (`0.15/Mbp`) | 1.0307 | 51.61 | 3,276 bp | **0.7840** |

### Key Tradeoffs & Known Limitations

1. **Correctness & Strain Preservation Over Aggressive Contiguity**:
   - In `asm_accuracy`, misassemblies and duplication (`|dup - 1|`) directly multiply genome fraction, whereas NGA50 is reported separately. Both `StrataGraph-SR` and `StrataGraph-LR` intentionally break contigs at ambiguous multi-copy or inter-strain repeat boundaries whenever paired-end or long-read spanning support is non-bijective. This yields low misassembly rates (`0.15/Mbp` on ONT, `0.42/Mbp` on 1 Gbp Illumina) and `1.002–1.031` duplication ratios, at the cost of lower NGA50 than aggressive scaffolding/repeat-collapsing assemblers.
2. **Short-Read Strain Co-Assembly Limit on 98.5%-ANI Strains**:
   - On `dev_sets/sr_strains/`, the dominant *E. coli* strain (`85x`) reaches `95.30%` genome fraction while the `14x` 98.5%-ANI minor strain reaches `50.30%` because genomic intervals identical across $\ge 105\text{ bp}$ between the two strains collapse into shared unitigs (evaluated uniquely by MetaQUAST `--unique-mapping`). On `dev_sets/ont_strains/`, long-read syncmer chains + strain-specific read threading recover **both** *E. coli* strains cleanly (`86.86%` and `84.56%` genome fraction).
3. **Ultra-Low Coverage Floor (`< 3.5x–5.5x`)**:
   - Requiring `count >= 2` solid $k$-mers (with mercy rescue on `<= 14x` strata) in SR and `count >= 3` solid syncmers (with mercy transitions at $k_m=3,5$) in LR prevents chimeric error-graph explosion on deep datasets, while limiting recovery on genomes near `~3x` short-read depth (`../dev/mini/` *P. aeruginosa* at `3.2x` high-GC depth recovers `47.26%`, whereas higher-coverage members recover `65.6%–84.8%`) or `~5.5x` ONT depth (*P. aeruginosa* at `5.5x` recovers `50.66%`, whereas `>= 10x` members recover `86.8%–97.6%`).

---

## Research References

1. Li, D., Liu, C.-M., Luo, R., Sadakane, K., & Lam, T.-W. (2015). **MEGAHIT: an ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph.** *Bioinformatics*, 31(10), 1674–1676. *(Iterative multi-$k$ assembly and low-depth mercy $k$-mer rescue).*
2. Nurk, S., Meleshko, D., Korobeynikov, A., & Pevzner, P. A. (2017). **metaSPAdes: a new versatile metagenomic assembler.** *Genome Research*, 27(5), 824–834. *(Local coverage-ratio-based tip, bulge, and chimeric edge simplification across uneven metagenomic abundances).*
3. Edgar, R. (2021). **Syncmers are more sensitive than minimizers for selecting conserved $k$-mers in biological sequences.** *PeerJ*, 9, e10805. *(Context-independent open syncmer selection).*
4. Benoit, G., Raguideau, S., James, R., Phillippy, A. M., Chikhi, R., & Quince, C. (2024). **High-quality metagenome assembly from long accurate reads with metaMDBG.** *Nature Biotechnology*, 42, 1378–1383. *(Iterative multi-order minimizer-space de Bruijn graphs over homopolymer-compressed anchors).*
5. Shaw, J., Marin, M. G., & Li, H. (2025). **Myloasm: strain-level metagenome assembly with noisy long reads.** *(SNP-aware overlap filtering to preserve closely related microbial strains).*
6. Lee, C., Grasso, C., & Sharlow, M. F. (2002). **Multiple sequence alignment using partial order graphs.** *Bioinformatics*, 18(3), 452–464. *(Directed acyclic Partial Order Alignment and heaviest-bundle consensus).*
