# pmsa — posterior-consistency multiple sequence aligner

Single C++17 source (`msa.cpp`), no external libraries, CPU only (std::thread,
thread count = 3rd argument of `run.sh`). No GPU is used.

## Algorithm

1. **Pair posteriors (all pairs, parallel).** A 5-state pair HMM (Match, two
   short-gap states Ix/Iy, two long-gap states Ix2/Iy2) is run with
   forward-backward in row-scaled probability space. The transition parameters
   are the published ProbCons defaults (gap open 0.0120 / 0.0080, extend
   0.397 / 0.899, and the initial distribution). Match emissions are odds ratios
   p(a,b)/(q_a q_b) derived from BLOSUM62: joint p(a,b) ∝ q_a q_b exp(λT·S_ab)
   with λ = ln2/2 and temperature T = 0.85, which slightly flattens BLOSUM62 for
   remote homologs. The code can also evolve the model to longer distances
   (matrix power through a Jacobi eigendecomposition) and average several
   models' posteriors, but this is off by default. Match posteriors ≥ 0.01 are
   stored as sparse matrices.
2. **Distances / guide tree.** d(x,y) = 1 − (max expected accuracy score of the
   pair)/min(|x|,|y|). The guide tree is UPGMA (average linkage) on d.
3. **Consistency.** Two rounds of the transform
   P'(x,y) = [w_d·P(x,y) + Σ_{z≠x,y} P(x,z)·P(z,y)] / (w_d + N − 2). This is
   sparse × sparse into a dense accumulator, then re-sparsified at 0.01. The
   classic formula (P(x,x) = I) gives the direct term weight 2, a fraction of
   2/N. Here that fraction is at least 0.5 (w_d = max(2, N − 2)), so with many
   sequences the direct pair evidence is not drowned by indirect paths. The
   result is identical to the classic formula at N = 4. On synthetic 30–80
   sequence families this raised TC from 0.42 to 0.53, and it kept dev/mini
   within noise (0.500 → 0.491).
4. **Progressive alignment.** Along the tree, two profiles are aligned by
   Needleman–Wunsch that maximizes the summed consistency posteriors of all
   cross pairs that fall into the same column (MEA, no gap penalties). The gap
   model therefore lives entirely in the pair HMM. Residues with no confident
   partner stay unaligned instead of being forced into columns, which suits
   unalignable inserts and terminal extensions.
5. **Iterative refinement.** 100 rounds of random bipartition of the sequences.
   Each side is projected (all-gap columns removed) and the two sides are
   realigned with the same MEA profile–profile DP. The summed-posterior
   objective cannot decrease.

Output keeps the input names, order and residues (case preserved), with '-' gaps.

## Experimental knobs (environment variables, defaults in brackets)

`PMSA_CONS` consistency rounds [2], `PMSA_DW` minimum direct-term fraction [0.5], `PMSA_REFINE` refinement iterations [100],
`PMSA_MODELS` model list `temp:power:weight,...` [0.85:1:1], `PMSA_GO`/`PMSA_GE`
gap-open / extend-length multipliers [1], `PMSA_PROF` profile-rescoring second
pass [off], `PMSA_W` sequence weighting [off].

## Development results (dev/mini, 8 BAliBASE RV11 families)

Baseline (T=1): TC 0.469, SP 0.693. T=0.85: TC 0.500, SP 0.721.
Final (T=0.85, direct weight 0.5): TC 0.491, SP 0.723.
Runtimes are all under 0.5 s per dev family. A synthetic stress case of 142
sequences of about 600–1500 aa runs in 80 s using 2.9 GB; 142 sequences of about 2000 aa run in 351 s using 8.2 GB.

I also built synthetic benchmarks (`sim.py`, `sim2.py`, outside `align/`): the
dev sequences are evolved along random trees under a BLOSUM62-derived Markov
model with gamma rate variation, indels, large insertions and terminal
extensions. They were used to check structural choices. None of these helped:
profile rescoring (arithmetic and log mixing), sequence weighting, model
ensembles, other gap multipliers, or more consistency rounds (3–4 rounds hurt
clearly).

## Commands

    cd align && ./build.sh            # g++ -O3 -std=c++17 -pthread -o bin/pmsa msa.cpp
    ./align/run.sh in.fasta out.afa 8
    # run.sh falls back to PMSA_CONS=0 PMSA_REFINE=0 and then to a gap-padded
    # alignment if the binary fails, so output is always valid
    ./eval.sh /tmp/out                # dev/mini evaluation with ../score.py
    DS=/tmp/sim ./evalx.sh /tmp/os    # synthetic set
