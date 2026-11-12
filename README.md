# StrataGraph

StrataGraph assembles short and long reads on CPUs.

| Fact | Value |
| --- | --- |
| Category | assembly |
| Built by | gemini-4-carbon-high |
| Source | C++; Not recorded lines of code |

Rank 15 of 23 in the assembly Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 33.8 | 84.6 |
| Quality | 42.2 | 94.3 |
| Speed | 100.0 | 48.5 |

## How it works

![StrataGraph, assembly, 12 stages: Prepare the selected reads; Split chimeric token chains; Fill missing tokens; Filter and rescue graph words; Build de Bruijn graphs; Extract unitigs and cycles; Clip weak graph tips; Prune weak graph bridges; Collapse short graph bubbles; Resolve supported repeats; Reconstruct base consensus; Purge redundancy and write](docs/flow.svg)

*Figure 1. How StrataGraph works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*



## Design compared with established tools

![StrataGraph ranks 15 of 23 in assembly (Combined 33.8, SOTA baseline 84.6). It uses 13 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. StrataGraph beside the established assembly tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to StrataGraph. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for assembly.

### Run it on your own data

You need the reads of one metagenome sample as FASTQ files.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file, which names the read files:

| File | Content |
| --- | --- |
| `manifest.tsv` | A tab-separated text file with the header line `sample`, `tech`, `files` and one row for the sample. `sample` is a name of your choice. `tech` is `illumina`, `ont` or `hifi`. `files` holds the FASTQ files, separated by commas, as paths relative to the directory of the manifest: for `illumina` two files, the first mates and then the second mates; for `ont` or `hifi` one file. |

The benchmark held one paired Illumina sample (2 x 151 bases, about 2.7 Gbp) and one Oxford Nanopore sample (about 16 Gbp), each of a community of about ten genomes, and no `hifi` sample.
Its FASTQ files were compressed with gzip.
The example makes the manifest for the paired Illumina reads of one sample, `S1`; put the names of your read files in place of `S1_R1.fq.gz` and `S1_R2.fq.gz`:

```bash
printf 'sample\ttech\tfiles\nS1\tillumina\tS1_R1.fq.gz,S1_R2.fq.gz\n' > manifest.tsv
```

Build the tool once:

```bash
(cd assembly-stratagraph/tool && bash build.sh)
```

Run the tool with three arguments: the manifest, the output file and the number of threads.
The tool writes its intermediate files into the current directory, so work on a disk with free space.

```bash
bash assembly-stratagraph/tool/run.sh manifest.tsv contigs.fa 8
```

`contigs.fa` holds the assembled contigs as FASTA text.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `21ac24a488c4a410e40cb7c430ffd3a6791c897cf08ff652259a40a936029108`.
Catalog key: `assembly/agent/gemini-4-carbon-high/21ac24a488c4a410e40cb7c430ffd3a6791c897cf08ff652259a40a936029108`.


## License

See [LICENSE](LICENSE).
