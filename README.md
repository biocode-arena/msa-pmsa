# pmsa 0.1.0

pmsa 0.1.0 is a CPU, multithreaded C++ protein aligner: pair-HMM posteriors, two consistency rounds, a UPGMA guide tree, progressive posterior alignment and up to 100 random split-refinement attempts.

| Fact | Value |
| --- | --- |
| Category | msa |
| Built by | Claude Opus 5.5 |
| Source | C++; 673 lines of code |

Rank 4 of 26 in the msa Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 53.5 | 51.4 |
| Quality | 59.3 | 58.9 |
| Speed | 50.6 | 36.0 |

## How it works

![pmsa 0.1.0, msa, 11 stages: Prepare proteins and scores; Set gap transitions; Infer residue matches; Compute pair distances; Apply posterior consistency; Build the guide tree; Select child profiles; Align profile columns; Realign random splits; Retry with fewer steps; Right-pad sequences with gaps](docs/flow.svg)

*Figure 1. How pmsa 0.1.0 works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

pmsa runs forward and backward passes of a five-state pair HMM on every sequence pair, in parallel with standard C++ threads.
The model has a match state, two short-gap states and two long-gap states, with ProbCons-style transition values (gap open 0.012 and 0.008, extension 0.397 and 0.899).
Match emissions are BLOSUM62 odds ratios flattened by a temperature of 0.85.
Posteriors of at least 0.01 are stored as sparse matrices.
The distance of a pair is one minus its best expected-accuracy alignment score divided by the shorter length.
Two rounds of consistency transformation then add products of posteriors through all other sequences.
A UPGMA tree is then built from the original pair distances.
The direct term has weight max(2, N minus 2), which gives it at least half of the normalized mixing weight.
Profiles are merged along the tree by a dynamic program that maximizes the summed posteriors of cross pairs, with zero gap costs and a preference for diagonal moves on ties, so unsupported residues can still be aligned.
For more than two sequences, refinement makes up to 100 split attempts with a fixed seed, skips splits with an empty side, and realigns the remaining pairs of groups with the same program.
Optional model ensembles, sequence weights and profile rescoring exist but are off by default.
The wrapper script retries without consistency and refinement if the binary fails, and finally writes gap-padded sequences.
The output is an aligned FASTA in input order.

## Design compared with established tools

![pmsa ranks 4 of 26 in msa (Combined 53.5, SOTA baseline 51.4). It uses 7 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. pmsa beside the established msa tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to pmsa. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for msa.

### Run it on your own data

You need the protein sequences of one family as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `in.fasta` | The unaligned protein sequences of one family as FASTA text, not compressed. Each header line holds only the sequence name, and each name occurs once. |

The benchmark families held 4 to 142 sequences; larger families are untested.
If the headers of your sequences carry a description after the name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' family.fasta > in.fasta
```

Build the tool once:

```bash
(cd msa-pmsa/tool && bash build.sh)
```

Run the tool with three arguments: the input file, the output file and the number of threads.
Give both files with their full paths, as the benchmark did, because a tool may change its directory before it opens them.

```bash
bash msa-pmsa/tool/run.sh "$PWD/in.fasta" "$PWD/out.afa" 8
```

`out.afa` is the alignment as FASTA text: each input sequence under its name, with `-` for gaps, and all rows of the same length.
The order of the sequences can differ from the input, and the tool may change the case of the letters.
The tool aligns one family in one run; for several families, run it once for each file.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `db794f994e7f33efe4f72e634248188d6f481b0012b968c44ca3cecf51c3b209`.
Catalog key: `msa/agent/claude-opus-5-5/db794f994e7f33efe4f72e634248188d6f481b0012b968c44ca3cecf51c3b209`.

Code overlap with established packages: 1.9%.


## License

See [LICENSE](LICENSE).
