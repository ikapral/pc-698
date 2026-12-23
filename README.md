# PC-698 | A connected eight-wave channel in a pinned random-mass chain

**Oleg Beletsan** · Lomonosov Moscow State University (MSU) · [ORCID](https://orcid.org/0009-0001-2236-5778)

[Submitted partial result and full derivation](RESULT.md) · [Work log](log.md) · [Replay output](replay.txt)

For 201 coupled sites we locate a transverse harmonic resonance from input modes 1 and 18 to mode 127. Interval arithmetic certifies a nonzero formal cubic-order force coefficient. The existence proof and a local probability bound are the scope of the submission. All other notes are supporting or exploratory material.

Run the focused check with Python 3.12 from this directory.

    python -B replay.py

## Research handoff

**Status — unresolved.** These are AI-assisted research notes, test cases and reproduction tools. No independent external referee has certified the proofs. No priority claim is made. [Кратко по-русски](START-RU.md) · [Verification guide](REPRODUCE.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-698)

## The question we could not settle

For a pinned chain with random masses and a weak quartic onsite potential, does initially band-limited energy approach equipartition in a time that stays finite in the large-system limit at every sufficiently small fixed positive nonlinearity? Or is there a positive threshold? The observed regimes with times proportional to $g^{-2},g^{-4},g^{-6}$ do not determine the asymptote. See [Fu et al., Eqs. 16–19 and the disordered lattice discussion](https://arxiv.org/abs/2603.23347).

We worked with a specific normalization, fixed endpoints, $K=\mathrm{tridiag}(-1,5,-1)$, $M=\mathrm{diag}(m_x)$, independent $m_x\sim U[1/2,3/2]$, and
$$
 H=\tfrac12 p^\top M^{-1}p+\tfrac12 X^\top K X+\tfrac g4\sum_x X_x^4=N.
$$
Order $KF_j=\omega_j^2 MF_j$ by increasing frequency, $F^\top MF=I$. In canonical modal coordinates $Q=F^\top MX$, $P=F^\top p$, measure $E_j=(P_j^2+\omega_j^2 Q_j^2)/2$. For the band protocol set equal energies $N/\lfloor N/10\rfloor$ in the lowest tenth, zero elsewhere, then scale both fields by one positive factor to get $H=N$. The three-site benchmark uses two excited modes instead.

For $U=\{\lfloor N/2\rfloor,\ldots,N\}$ with one-based indices, let bars denote time averages from zero, $M_U=\sum_{U}\bar E_j$, $w_j=\bar E_j/M_U$. We use
$$
 \xi=\frac{4M_U}{N\sum_j\bar E_j}\exp(-\sum_U w_j\log w_j)
$$
with zero at $M_U=0$. Define $T_N$ by the first crossing of $1/2$, infinity if absent. This is one operational test. A first crossing does not guarantee permanent equilibration.

## Start here, depending on your goal

| Goal | Best starting point | What could go wrong |
|---|---|---|
| Audit the claim most directly relevant to the question | [Lower-band memory P](research/v21/v20/v19/v18/Memory-P.md) and [earlier internal critique](research/v21/v20/v19/v18/reviews/memory.md) | The time exponent must be fixed before taking limits. Check constants and exceptional sets. |
| Test a resonance-counting method | [57-site sample](research/v21/v20/v19/v18/v17/Resonance.md), [holdout](research/v21/v20/v19/v18/holdout.txt), [coupling experiment](research/v21/v20/v19/v18/embedding.csv) | A resonance in an isolated box can vanish after joining the chain. |
| Benchmark nonlinear energy exchange | [Three-site construction](research/v21/v20/Flat.md), [original ODE runs](research/v21/v20/transfer.csv), [return times](research/events.csv) | The large transfer uses special preparation and detuning. |
| Study the 201-site example | [Certificate](research/v21/v20/v19/Certificate.md), [normal form](research/v21/v20/v19/Saturation.md), [spectrum](research/v21/v20/Spectra.md), [switching](research/v21/v20/Switching.md) | A list of candidate channels is not a set of simultaneous resonances. |
| Study reduced stochastic models | [One-bit example](research/v21/README.md), [projection identity](research/Kernel.md), [return-time bounds](research/Clock.md), [memory lower bound](research/Large.md) | Repeated visits to the same environment have correlated durations. |
| Review formal integrals | [Revised weight calculation](research/v21/v20/v19/v18/Weights-R.md) and [review](research/v21/v20/v19/v18/reviews/weights.md) | This concerns two polynomial correction equations with uniform gradient bounds. |

The linked technical notes are mainly in Russian, with an English mathematical appendix in the first item. The findings below are summarized in English so the package can be used without the original conversation.

## What appears reusable

### A. A falsifiable claim about the order of limits

The proposed fixed-order argument states, for every **fixed** $p>0,\epsilon>0$,
$$
 \lim_{g\downarrow0}\limsup_{N\to\infty}
 \Pr_m\!\left[\exists \phi,\ 0\le t\le g^{-p}:
 \sum_{j\in U} E_j(t)>\epsilon N\ \text{or}\ \sum_j E_j(t)<(1-\epsilon)N\right]=0 .
$$
If correct, the entropy bound $e^{-\sum w_j\log w_j}\le |U|$ suppresses crossing on those windows. The proof uses local spectral bounds, normal-form corrections to energies across cuts and a sum over typical blocks. **Treat this as a proof target.** First audit the finite-window transversality argument and the localization estimates for the mass-dependent eigenvalue pencil. Then check the control of fields on typical blocks uniformly over phases. The unbounded-time alternative at fixed g survives either way. A close comparison is [De Roeck, Huveneers & Prośniak](https://arxiv.org/abs/2308.11243), with a different disorder model.

### B. A failed shortcut that can save computation

In 100,000 independent 57-site Dirichlet boxes, 19 met the fixed screen $|4\omega_b-3\omega_a-\omega_c|<10^{-3}$, $a<b<c$, $\omega_b^2\le2.82$, $\omega_c^2\ge4.99$. This estimates a harmonic frequency event only. A separate stress test embedded a specially tuned box in 171 sites. With disconnected boundaries all 256 samples met the detuning tolerance. With physical bonds only 1 of 256 still did under maximum-overlap matching. The [full table](research/v21/v20/v19/v18/embedding.txt) records both 171 and 399 sites. These tests use different ensembles. Never multiply their observed fractions to infer a transport rate.

### C. A three-site benchmark with an analytic prediction

For masses near $(0.74418360152,0.68492421625,0.683)$, the [integer interval calculation](research/v21/v20/flat-check.txt) encloses a root with $\omega_1-2\omega_2+\omega_3=0$ and zero averaged curvature along $(1,-2,1)$. The coupling survives. Use the supplied [root data](research/v21/v20/root.txt) for precision. With the first-order shift of mass 1 in [transfer.py](research/v21/v20/transfer.py), $s=gt$, $a=1.5/\omega_1$, $b=1.5/\omega_2$ evaluated at the root,
$$
 E_3\ \longrightarrow\ \omega_3\frac{ab\tanh^2(\lambda s)}{2a+b-b\tanh^2(\lambda s)},\qquad \lambda\simeq0.05034922 .
$$
Taking small g first and large s second gives about 28.66% of total energy in the initially empty mode. The unshifted example instead returns periodically in the limiting model. Mixing these two parameter choices changes the experiment. No infinite chain has been inferred from this trimer.

### D. A finite-volume test of saturation

The 201-site construction uses $3\omega_1-4\omega_{18}+\omega_{127}=0$. A local normal-form argument predicts $E_{127}=O(g^2)$ at exact harmonic matching and an attainable $O(g^{4/3})$ when the nonlinear shift is compensated within $O(g^{7/3})$. The initial phases affect the required compensation. The [slow orbit data](research/v21/v20/v19/orbits.csv) solve a reduced ODE. We did not integrate the 201-site dynamics to these long times.

For a channel matrix A and the leading action Hessian B the physically relevant kernel is $\ker(A^\top BA)/\ker A$. In the 38,760-column dictionary on this sample, the 38,639 zeros represent cancelling action changes. All 1,023 nonempty subsets of the ten nearest candidates were tested separately. The [subset check](research/v21/v20/subsets.txt) is useful for detecting implementations that confuse an isotropic vector with a kernel vector.

### E. A failure mode of stochastic coarse graining

A random observation time on a periodic three-site orbit gives a binary process with one-step probabilities $1/2$ and deterministic reversal after two quarter-period steps. The missing information is one bit in the limiting example. Preserving the phase branch restores predictability. For repeated returns, retaining a period specific to each realization is more accurate than resampling it. In 0.22, a proposed lower bound for a specific conditioned 201-site ensemble requires $M\gtrsim g^{-1/3}$ discrete latent states for fixed total-variation accuracy below one if the environment is discarded. It does not apply when the environment is supplied to the model. The long-time arguments assume regular cycles away from the separatrix and lack explicit usable cutoffs in g. Related methodology already exists in [Aristoff, Johnson & Perez](https://arxiv.org/abs/2305.20083).

## The outstanding estimate

At fixed g set $U_N(z)=\mathbb E[e^{-zT_N}]$ with $e^{-z\infty}=0$. The exact identity
$$
 \lim_{z\downarrow0}\liminf_{N\to\infty} U_N(z)
 =\lim_{T\to\infty}\liminf_{N\to\infty}\Pr(T_N\le T)
$$
follows by bracketing the exponential at time T. A value of one means that for any tolerance a common finite time suffices with high probability in the large-volume limit. A value below one requires interpretation and may reflect times growing with N. It does not by itself prove a sharp transition in g.

[Equations (11)–(12)](research/Environment.md) reduce the approximation problem to controlling a sum of first-passage prediction errors weighted by visits. We have **no uniform estimate** on this sum as N grows and z decreases. The missing physics is sustained exchange between different resonant regions with back-reaction, returns and enough excited modes to raise the entropy. A useful next test would track the same embedded modes across successive returns, conditioning on masses and past currents, and compare the true first-passage distribution to a reduced model at several N. The data here do not establish which side of the threshold alternative holds.
