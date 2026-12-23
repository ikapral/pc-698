# An eight-wave channel from the prepared band of a connected random-mass chain

**Physics Commons PC-698 · Partial result for expert review**  
Oleg Beletsan · Lomonosov Moscow State University (MSU) · [ORCID](https://orcid.org/0009-0001-2236-5778)

## Scope of the claim

Consider $M\ddot X+KX=-gX^{\circ3}$ with fixed ends, $K=\mathrm{tridiag}(-1,5,-1)$, $M=\mathrm{diag}(m_x)$, $1/2<m_x<3/2$. This gives unit neighbour springs and pinning 3. Let $KF_j=\omega_j^2 MF_j$, in increasing order with one-based indices, $F^\top MF=I$ and $F_{1j}>0$. Take $N=201$ and the preparation of [the overview](README.md) with modes 1 through 20 occupied. Let $a=1$, $b=18$, $c=127$ and set $D=4\omega_b-3\omega_a-\omega_c$.

**Finite-volume proposition.** There is an interior mass vector at which $D=0$, the seven intermediate inverses in the calculation below exist and the normalized coefficient V of the order-three formal force on mode c satisfies
$$
 -0.00027724714629\ \le V\le\ -0.00027724714628 .
$$
The crossing is transverse. In a sufficiently small fixed coordinate patch of the independent uniform mass ensemble, the probability of $|D|<\eta$ with $|V|>0.00027$ is bounded above and below by positive constants times $\eta$ as $\eta\downarrow0$. This last assertion is local. No numerical value of the probability constant is claimed.

This addresses one microscopic requirement for the proposed eight-wave mechanism in [PC-698](https://openrsi.foundation/openrsi-physics/#commons/p/PC-698). A harmonic match can survive in a fully connected sample with the required ranks and a nonvanishing coefficient. Its occurrence does not establish a kinetic rate. The thermodynamic threshold, irreversible transfer and continuation of the reported power laws remain open.

## 1. Definition and derivation of the coefficient

Extract the term proportional to the fourth power of the negative-frequency input b and third power of the positive-frequency input a. These are formal complex variables multiplying the physical displacement shapes, with factors $e^{-i\omega_b t}$ and $e^{i\omega_a t}$ respectively. Real inputs include the conjugate variables. Treating them independently isolates the indicated coefficient, with no factors of two from a cosine convention. All other mode amplitudes are set to zero solely for extraction of this polynomial coefficient. The channel exists in the multimode polynomial. We do not bound the net force for a given multimode phase choice.

Set $U_{10}=F_b$, $U_{01}=F_a$. At odd total degree $p+q$ define
$$
 S_{pq}=\sum_{(p_1,q_1)+(p_2,q_2)+(p_3,q_3)=(p,q)}
 U_{p_1q_1}\circ U_{p_2q_2}\circ U_{p_3q_3},
$$
using ordered triples of nonnegative indices with each total degree positive and odd. The symbol $\circ$ denotes componentwise multiplication. A cubic vertex raises the power of g by one. Adding the three child degrees gives the power $(p+q-1)/2$. Applying the linear differential operator to the harmonic at $p\omega_b-q\omega_a$ therefore gives the recursion
$$
 U_{pq}=-[K-(p\omega_b-q\omega_a)^2M]^{-1} S_{pq}.
$$
Only $(0,3),(1,2),(2,1),(3,0),(2,3),(3,2),(4,1)$ are needed. At $(4,3)$ use
$$
 V=-F_c^\top S_{43}.
$$
There is no inversion of the resonant final block. Projection by $F_c^\top$ follows directly from the mass normalization of the modal acceleration. This defines a formal particular-solution coefficient. It is not a transition probability or the entire third derivative of a solution with specified initial conditions.

## 2. Interior witness and proof of existence

The 201 masses are
$$
 m(t)=\frac{39}{40}\big(s,(1.499,t)^{\times 28},1.499,\mathrm{reverse}(s)\big)+10^{-8}d ,
$$
where s consists of 65 copies of 1.06 followed by seven copies of 0.52. The fixed integer vector d is [shifts.txt](research/v21/v20/v19/shifts.txt). The construction was deliberately selected. No prevalence estimate is inferred from its selection. The two rows of [brackets.txt](research/v21/v20/v19/brackets.txt) hold integers with common denominator $10^{440}$. The first column brackets t near 1.37443628652602. The remaining columns seed enclosures of the three **squared** frequencies. Rounded decimal masses alone cannot reproduce exact resonance.

The standalone [verification program](research/v21/v20/v19/witness.py) evaluates rational intervals. Multiplication and reciprocal endpoints round outward, and square roots use integer square roots. The search mode is optional and is never needed for the proof. The following steps specify the checks.

1. For a test value l, start $p_0=1$, $p_{-1}=0$, and iterate $p_i=(5-lm_i)p_{i-1}-p_{i-2}$. These are leading minors of $K-lM$. With nonzero minors the sign changes count negative pivots, hence eigenvalues below l by congruence with the mass-scaled matrix. At both endpoint masses the intervals around each seed y are $[(y-10^{190}),(y+2\cdot10^{190})]/10^{440}$. The counts at these endpoints are $j-1,j$ for each required j.
2. All masses stay in the allowed open interval. The mass-weighted Jacobi matrix has simple eigenvalues because its off-diagonals never vanish. D is continuous. At the two endpoints $10^{230}D$ lies respectively in $[-0.28459650490828,-0.28459650490827]$ and $[0.33910835719915,0.33910835719916]$. Thus at least one root lies between them.
3. Increasing t increases M in the positive semidefinite order. The min–max principle bounds every squared frequency on the bracket by the corresponding endpoint enclosures. Starting with $f_0=0,f_1=1$, use the same second-order recurrence for the eigenvector and normalize by $\sqrt{f^\top Mf}$. Differentiation gives $\omega'_j=-\omega_j F_j^\top M'F_j/2$. The changing sites are 74, 76, …, 128 in one-based numbering. The derivative of D lies in $[0.20790162070247,0.20790162070248]$, so the root is unique within this bracket.
4. Interval tridiagonal elimination for each intermediate linear system checks every pivot before division. Evaluation of the ordered sums in §1 gives the stated interval for V throughout the bracket. The [saved output](research/v21/v20/v19/witness.txt) includes the three eigenvalue enclosures. Only this witness is used for the main existence result.

## 3. Local probability and limitations

Nonzero directional derivative makes D a valid first coordinate in a local chart $(D,y)$ by the inverse function theorem. Simplicity, strict mass bounds and continuity of the seven inverses allow a smaller closed rectangle $[-d_0,d_0]\times Y$ with Y of positive volume, everywhere $|V|>0.00027$. Under independent uniform masses, the transformed density is the absolute Jacobian of the inverse chart, continuous and bounded between positive constants $c_1,c_2$. For $0<\eta<d_0$ the joint probability of membership in this patch and $|D|<\eta$ is between $2c_1|Y|\eta$ and $2c_2|Y|\eta$. The exact surface itself has zero mass in the patch. Neither this patch nor its bounds are uniform in N.

Two checks illustrate why a thermodynamic inference would be premature.

* The [fixed frequency screen](research/v21/v20/v19/v18/holdout.py) found 19 hits in 100,000 independent 57-site Dirichlet boxes with $\omega_b^2\le2.82,\ \omega_c^2\ge4.99,\ a<b<c,\ |4\omega_b-3\omega_a-\omega_c|<10^{-3}$. It imposed neither a rank nor a force test.
* The [embedding experiment](research/v21/v20/v19/v18/embedding.py) used a different, deliberately tuned 57-site block with modes 1,18,57. Only the two interface off-diagonals varied. Each mode was tracked by maximal squared overlap in mass-weighted coordinates. At full coupling, one of 256 environments of total size 171 and zero of 128 of size 399 passed the frequency tolerance. None passed it jointly with the specified low/high rank test. This experiment tracks one triple per environment. It cannot exclude other triples.

## Review and reproduction

Run the following inside the indicated directory of a fresh checkout with Python 3.12 and assertions enabled.

    cd research/v21/v20/v19
    python -B witness.py

Alternatively run the root-level checks in [REPRODUCE.md](REPRODUCE.md). The publisher's [replay](replay.txt) also checks the stored embedding counts. There is no official automatic checker for PC-698. Additional derivations, including the long-time estimates and the stochastic reduction, are available for scrutiny as working notes. No acceptance of those additional claims is needed to verify this proposition.

The physical motivation and preparation follow [Fu et al.](https://arxiv.org/abs/2603.23347). For the multi-wave interpretation see [Lin et al.](https://arxiv.org/abs/2404.15147). For a different model of disorder and rigorous long persistence see [De Roeck, Huveneers and Prośniak](https://arxiv.org/abs/2308.11243). The proof above uses the displayed recursions, elementary spectral facts and interval computations.
