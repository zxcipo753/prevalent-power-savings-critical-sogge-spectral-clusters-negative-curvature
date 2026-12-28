# Prevalent power savings for critical spectral clusters in negative curvature

Qian Peng and Peiwei Wu · December 29, 2026  
Corresponding author · [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Companion program](verify.py) · [Citation metadata](CITATION.cff)

[Zenodo DOI for all editions](https://doi.org/10.5281/zenodo.25727971)

## Results

Let $M$ be a closed smooth manifold of dimension $d\ge 2$ and let $g$ have strictly negative sectional curvature. Write

$$
 E_g(\lambda,w)=\mathbf 1_{[\lambda-w,\lambda+w]}(\sqrt{-\Delta_g}),
 \qquad Q=\frac{2(d+1)}{d-1}.
$$

The half-width $w$ is measured in frequency. The estimates below hold at every sufficiently large real center for the whole spectral subspace, with arbitrary multiplicities. Fix $\delta>0$ and put $w=\lambda^{-\delta}$.

| Metric hypothesis | Upper bound for $\lambda^{-1/Q}\|E_g(\lambda,w)\|_{2\to Q}$ up to constants |
| --- | --- |
| Prevalent in $C^k$ for finite $k\ge k_0(d)$ | $\lambda^{-\min(\delta,\tau_k)/2}$ with $\tau_k=10^{-10}/k$ |
| Prevalent in $C^\infty$ for each prescribed $H$ | $H(\lambda)^{-1/2}$ |
| Every prescribed sufficiently regular metric | $(\log\lambda)^{-1/2}$ |

**Theorem A** gives the full factor $\sqrt w$ on $\lambda^{-\tau_k}\le w\le1$. The exponent works without common curvature pinching. The norm constant and starting frequency can depend on the metric. The same exponent works for $(2+Q)/2\le q\le\infty$. For any fixed $2<q_0<(2+Q)/2$ one may shorten the time exponent or increase the regularity threshold to obtain the full square root uniformly for $q\ge q_0$.

**Theorem B** gives the full factor down to $1/H(\lambda)$ for every fixed range $q\ge q_0>2$. Here $H\ge1$ is locally bounded and $\log H=o(\log\lambda)$. The smooth exceptional set and law may depend on $H$. A single draw works across all bands for each fixed translate and scale. A common subpower envelope also gives a single law and exceptional set for any prescribed countable family of such functions.

For $2<q\le\infty$ the reference power is

$$
 s(q)=\max\left\{\frac{d-1}{2}\left(\frac12-\frac1q\right),
                  \frac{d-1}{2}-\frac d q\right\}.
$$

On a common window, a critical saving factor $G$ transfers to $G^{\vartheta(q)}$ relative to $\lambda^{s(q)}$, with

$$
 \vartheta(q)=\min\left\{1,\frac{1/2-1/q}{1/2-1/Q}\right\}.
$$

## Fixed hyperbolic quotients

**Theorem C** treats compact real hyperbolic surfaces and three-manifolds of curvature $-1$. The localized wave kernel has a power saving over $\lambda^{d-1}$ through $(1+\varepsilon_X)\log\lambda$, with $\varepsilon_X>0$ depending on the quotient. In dimension three this implies

$$
 \limsup_{\lambda\to\infty}\frac{\log\lambda}{\lambda^2}
 \sup_x E_g(\lambda,\lambda^{-\delta})(x,x)
 \le \frac{1}{\pi(1+\varepsilon_X)} .
$$

This estimate for the full projector is logarithmic.

**Theorem D** concerns the torsion-free principal congruence quotients of norm-one units in maximal quaternion orders specified in §16. It gives $\|u\|_Q\lesssim_\eta\lambda^{1/Q-\eta}\|u\|_2$ even in $|P-\lambda|\le1$ under either condition below. Put $b_F=[F\bar F:F]$, $\beta_2=1/3$, $\beta_3=1/8$ and fix $0<\epsilon\le1$. The $P_0\asymp\lambda^{1/(100b_F)}/\log\lambda$ tests use one ideal above each selected completely split prime.

| Subspace in the unit window | Admissible $\eta$ |
| --- | --- |
| Span of at most $P_0^{1-\epsilon}$ joint Hecke eigenvalue patterns | $0<\eta<\epsilon\beta_d/(200b_F)$ |
| Selection whose prime eigenvalue vectors have joint codimension at least $P_0^\epsilon$ in $\mathbb C^{P_0}$ | $0<\eta<\epsilon\beta_d/(400b_F)$ |

All multiplicities within each pattern are allowed. Neither hypothesis is asserted for the full window. Section 17 derives the second bound and gives a criterion for the unrestricted problem.

## Reading guide and relation to the Weyl remainder

Sections 2–4 reduce the norm estimate to dyadic kernel bounds. Sections 5–9 construct the wave expansion, measure each ray by transverse expansion and prove the directional moment estimates. Sections 10–12 give signed tests, a witness on every prescribed tube and two obstructions to absolute summation. Sections 13–17 treat transverse disks, hyperbolic waves and Hecke correspondences.

The [original Weyl remainder paper](https://doi.org/10.5281/zenodo.25726366) already contains the fixed-endpoint expansion in §§3–4. Lemma 7 compares weighted lists of one or two rays in a common shell with separately prescribed endpoints. Proposition 8 gives common length records and an unfiltered fourth-moment obstruction for shrinking perturbations. The [updated Weyl paper](https://doi.org/10.5281/zenodo.25727988) uses transverse expansion for variable lengths in §5 and treats common records for fixed compact smooth families in Theorem O. The [orbital counting paper](https://github.com/zxcipo753/prevalent-sharp-orbital-counting-all-pairs-negative-curvature) uses higher moments for unweighted arcs at logarithmic distances.

Here a directional square-sum gain survives for lists of arbitrary fixed size. It controls the few angular pieces selected for a given spectral vector. Section 12.2 treats a single angular filter and every fixed even moment. Section 12.3 uses two independent draws from any Borel law on a compact smooth family, even of fixed size. At sufficiently short polynomial times the sum of the absolute averaged moment entries is exponentially large. Cancellation between entries remains possible. **A fixed power on full polynomial windows remains open for prevalent smooth metrics and for general prescribed smooth metrics.**

## Reproduction

Run the following commands in the directory containing the manuscript. The program uses the Python standard library and reads no input files.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

| Exact finite calculation | Coverage |
| --- | --- |
| Critical exponents, interpolation, tube scaling and transport | Dimensions 2–160, including 2,703 sampled exponent cases |
| Endpoint determinant after Schur elimination | 24 block Hessians |
| Deleting sources while retaining their targets | All 50,069 loop-free partial functional digraphs on 1–6 labeled vertices |
| Weighted incidence inequalities | 112,032 incidences in finite models, plus checks with marks up to 2 |
| Differentiated oscillatory integral | 208 monomial evaluations through order 12 |
| Signed tail and positive majorization | 765 real quadratic forms on eight points |
| Expansion and entropy inequalities | Exact tail margin and 100 sample record budgets, with finite-regularity threshold checks |
| Tensor Gram identity | 69,904 real entries and three small complex tensor tests |
| Mixed logarithmic derivative on hyperbolic space | 4,802 rational rectangles |
| Hecke lattice chains and denominator arithmetic | 22,155 lattices and 20,736 Gaussian trace tests |
| Packet and Gram matrix models | 21 Walsh triples, 40 contractions, 44 columns on 4,096 cubic samples, 11 matrix discrepancy tests and 255 rank tests |

These are finite algebraic and model checks. The geometric coding, analytic continuation, wave remainder, bilinear estimates, mixing, arithmetic group arguments and probability-one conclusions rely on the proofs in the manuscript.

[Repository](https://github.com/zxcipo753/prevalent-power-savings-critical-sogge-spectral-clusters-negative-curvature)
