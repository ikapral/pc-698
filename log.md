# Work log for PC-698

Oleg Beletsan, Lomonosov Moscow State University (MSU). AI-assisted investigation using OpenAI Codex for derivations, programming, literature work, internal critiques and drafting. This is a retrospective public summary of the research records for 22–23 December 2026 UTC. The local interaction history is retained separately. This summary is not a redacted AI session export.

## Problem and unsuccessful approaches

We explored low-band preparations, approximate spectral invariants, phase correlations, resonance networks and rare regions in the pinned random-mass chain. Equilibrium current estimates, a connected resonance graph and transfer in an isolated box each fell short of the required large-volume first-passage result. In particular neither absence of an exact invariant in a restricted polynomial ansatz nor a small one-step prediction error establishes thermalization. [Fixed-order notes](research/v21/v20/v19/v18/Memory-P.md) and [internal critiques](research/v21/v20/v19/v18/README.md) identify proof obligations.

## From 57 sites to a connected witness

* 0.16–0.17. Screened harmonic combinations, computed intermediate resolvents and tested a specially tuned 57-site Dirichlet box. Two 12,000-box datasets are included. In an isolated 57-site chain, mode 18 is outside the lowest tenth.
* 0.18. After internal review, restored the two interface bonds. Under maximum-overlap tracking none of 384 embeddings passed both frequency and band-rank tests. A separate holdout frequency screen found 19 hits among 100,000 boxes. Constructed a full 201-site example with both input ranks in the prepared band.
* 0.19. Broke the original reflection symmetry with deliberately selected small mass changes, retuned the alternating central parameter, then used integer intervals to certify the crossing. The normalized projected force lies between −0.00027724714629 and −0.00027724714628. Separated harmonic matching from the nonlinear frequency shift and investigated saturation.
* 0.20–0.22. Examined cancelling channel currents, a trimer with zero averaged curvature, and the memory of repeated crossings. The long-time arguments and the extrapolation problem are research notes. We did not obtain a thermodynamic threshold.

## Reproduction record

From the repository root, run the focused replay and the broader checks.

    python -B replay.py
    python -B verify.py --science

The first replays the connected witness directly and recounts the interface data. The second includes the fixed holdout and other selected checks. For the embedding experiment run the following in a working copy, as it rewrites a CSV.

    cd research/v21/v20/v19/v18
    python -B embedding.py
    python -B holdout.py

[Replay output](replay.txt) · [Earlier experiment output](research/v21/v20/v19/v18/embedding.txt) · [Holdout cases](research/v21/v20/v19/v18/holdout.txt) · [Reproduction and dependencies](REPRODUCE.md)

The public bundle includes selected files from 0.16–0.22, with a new English statement and focused verification driver. Unredacted session data, local paths and compiled executables are excluded. There is no official checking program for this problem.
