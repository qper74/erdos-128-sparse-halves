# Sparse halves in triangle-free graphs · Erdős problem 128

**AI-generated research draft, released for independent review.** OpenAI Codex generated the mathematical work specific to this project, wrote the exposition and code, and ran the computations. The primary model was **GPT-6.2 Astra** (`gpt-6.2-astra`, reasoning effort `xhigh`). The human operator selected the problem and authorized publication from the GitHub account **qper74**. Mathematical credit for the prior results and the adapted certificate data belongs to the sources cited below.

## Two results to check

1. **General bound.** The argument gives a set of exactly ⌊n/2⌋ vertices spanning at most **0.0239 n² edges** in every finite simple triangle-free graph on n vertices. It combines published maximum-cut bounds with fractional half constructions and sixteen exact integer certificates on all 410 triangle-free types on eight labeled positions up to isomorphism. The written inequalities and the translation to the verifier are open to independent mathematical review. [Main proof and interval table](problems/erdos-128/cut_flags.md) · [Cut completion](problems/erdos-128/cut_completion.md) · [Variance and filling arguments](problems/erdos-128/cut_profiles.md)
2. **Finite search.** The sharper **n²/50** bound holds through **25 vertices** in the project’s finite verification. The census gives exact maxima through order 19. At larger orders it combines sparse-subset pruning with restriction to smaller induced subgraphs. Counterexample searches can start at order 26. The full conjecture remains open. [Counts, proof, source hashes and reproduction instructions](problems/erdos-128/census.md)

## Reproduce the general bound

From the repository root, using [uv](https://docs.astral.sh/uv/), run the verifier with its bundled certificate. The recorded replay used Python 3.11.14 and NumPy 2.4.6. A Python environment with that NumPy version can run the same scripts directly.

```sh
uv run --python 3.11 --with numpy==2.4.6 python problems/erdos-128/check_cut_flags.py
python3 problems/erdos-128/check_fair_fill.py
python3 problems/erdos-128/census_check_witnesses.py < problems/erdos-128/census-results.txt
```

The first command checks 16 positive integer margins across the middle density range, the two tails and the coverage of the full density range. Its exit status is zero on success. The second checks a supporting estimate. The third enumerates all relevant halves of the stored finite extremizers. The full finite census uses separate, longer commands in the census document. [Recorded verifier output](verification.txt)

## Sources and adapted data

The general argument uses Balogh, Clemen and Lidický’s maximum-cut theorem, Razborov’s independent-set bound, and the completion argument recorded by Pablo Miguel Argudo. These inputs are referenced where used. [Balogh, Clemen and Lidický](https://arxiv.org/abs/2103.14179) · [Razborov](https://arxiv.org/abs/2104.09406) · [Argudo](https://github.com/pma1999/erdos-128-sparse-halves)

The certificate search used directions adapted from the 48 uncolored blocks in **Sonny, Unconditional 253/10000 Sparse Halves in Triangle-Free Graphs**, version 1.0.0. Root labels were permuted and directions were rescaled and rounded. The new interval combinations and their integer weights are checked in this repository. The source material and its adapted directions retain the **Creative Commons Attribution 4.0 International** license. [Original archive and notices](https://doi.org/10.5281/zenodo.24632351) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
