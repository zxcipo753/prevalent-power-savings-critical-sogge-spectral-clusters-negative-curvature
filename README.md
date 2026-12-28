# Prevalent power savings for critical spectral clusters in negative curvature

Qian Peng and Peiwei Wu · December 29, 2026  
Corresponding author · [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Companion program](verify.py) · [Citation metadata](CITATION.cff)

## Results

Let $M$ be a closed smooth manifold of dimension $d\ge 2$ and let $g$ have strictly negative sectional curvature. Write

$$
 E_g(\lambda,w)=\mathbf 1_{[\lambda-w,\lambda+w]}(\sqrt{-\Delta_g}),
 \qquad Q=\frac{2(d+1)}{d-1}.
$$

The bounds hold for all sufficiently large real centers and every vector in the spectral subspace, with arbitrary multiplicities. For fixed $\delta>0$, set $w=\lambda^{-\delta}$. The table gives upper bounds up to constants.

| Metric hypothesis | Critical norm divided by $\lambda^{1/Q}$ |
| --- | --- |
| Prevalent in each sufficiently large finite $C^k$ class | $\lambda^{-\min(\delta,\tau)/2}$ for some $\tau>0$ |
| Prevalent in $C^\infty$ for a prescribed $H$ | $H(\lambda)^{-1/2}$ |
| Every prescribed smooth metric | $(\log\lambda)^{-1/2}$ |

Theorems A and B give the factor $\sqrt{w}$ for all half-widths up to one and down to $\lambda^{-\tau}$ and $1/H(\lambda)$, respectively. Here $H\ge 1$ is locally bounded with $\log H=o(\log\lambda)$. The smooth exceptional set and perturbation law may depend on $H$. The finite-regularity theorem does not select a smooth metric. A fixed power for prevalent smooth metrics or for every prescribed smooth metric remains open.

For $2<q\le\infty$ the reference power is

$$
 s(q)=\max\left\{\frac{d-1}{2}\left(\frac12-\frac1q\right),
                  \frac{d-1}{2}-\frac d q\right\}.
$$

On a common window, a critical saving factor $G$ transfers to $G^{\vartheta(q)}$ relative to $\lambda^{s(q)}$, with

$$
 \vartheta(q)=\min\left\{1,\frac{1/2-1/q}{1/2-1/Q}\right\}.
$$

The full square-root factor in Theorems A and B holds throughout every fixed range $q_0\le q\le\infty$ with $2<q_0<Q$. In Theorem A the duration exponent can depend on $q_0$, $k$ and the metric. Theorem C recovers the full logarithmic gain for every fixed $q>2$.

## Reading guide

Sections 2–4 reduce the estimate to bounds on two signed kernels. Sections 5–6 construct the wave expansion with a growing number of transport coefficients. Sections 7–9 count nearly coincident rays, estimate the moments and transfer the bounds to the original spectral subspace. Sections 10–12 give signed tests, a local lower bound for the width dependence and a limitation of termwise averaging for smooth perturbations.

The [earlier Weyl remainder paper](https://doi.org/10.5281/zenodo.25726366) treats a counting function. The present paper gives the fixed-endpoint arguments needed for the projection norms. The prescribed smooth logarithmic estimate uses the benchmark of [Huang and Sogge](https://doi.org/10.1007/s00222-025-01315-2). The text also derives it by stopping the argument at logarithmic time.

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
| Weighted incidence inequalities | 112,032 incidences in finite models |
| Differentiated oscillatory integral | 208 monomial evaluations through order 12 |
| Signed tail and positive majorization | 765 real quadratic forms on eight points |

These checks cover algebra and finite models. The analytic continuation, wave remainder, bilinear estimates, geodesic counting and probability arguments are proved in the manuscript and lie outside the program's scope.

[Repository](https://github.com/zxcipo753/prevalent-power-savings-critical-sogge-spectral-clusters-negative-curvature)
