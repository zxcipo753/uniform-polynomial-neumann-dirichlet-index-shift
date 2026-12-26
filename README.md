# Uniform polynomial growth of the Neumann–Dirichlet index shift

Peiwei Wu and Qian Peng · December 26, 2026  
Corresponding author [Qian Peng](mailto:zxcipo753@gmail.com)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Citation metadata](CITATION.cff) · [Zenodo archive (all versions)](https://doi.org/10.5281/zenodo.25645739)

## The comparison

How many Neumann levels lie at or below the $k$th Dirichlet eigenvalue if the open set can change with $k$?

For a nonempty bounded open set $\Omega\subset\mathbb R^d$, let $\lambda_j$ and $\mu_j$ be the variational levels of the Dirichlet and Neumann Laplacians. Both indices start at one, with $\mu_1=0$. **Theorem 1** gives, for every $d\ge3$ and every $0<\gamma<(d-2)/d$,

$$
\mu_{k+\lceil c(d,\gamma) k^\gamma\rceil}(\Omega)\le \lambda_k(\Omega)
\qquad (k\ge1).
$$

One positive constant works for all such sets and all indices at the chosen dimension and exponent. The set may be disconnected, the boundary may be irregular and the Neumann form embedding need not be compact.

Equation (1.3) compares the powers obtained by the two arguments. A single number in the middle column is attained. All upper endpoints written with a strict inequality are excluded from the corresponding result.

| Dimension | Bilinear restriction (Appendix A) | Theorem 1 |
| --- | --- | --- |
| $3$ | $1/10$ | $0<\gamma<1/3$ |
| $4$ | $0<\gamma<1/4$ | $0<\gamma<1/2$ |
| $5$ | $12/37$ | $0<\gamma<3/5$ |
| $d\ge6$ | $\left((d+2)/(d-2)+3/(d-1)\right)^{-1}$ | $0<\gamma<(d-2)/d$ |

The general endpoint $\gamma=(d-2)/d$ and the order $k^{1-1/d}$ in [Freitas and Gama, Conjecture 1](https://arxiv.org/abs/2405.18079) remain open here.

## Planar sets

Theorem 1 gives the same comparison with $\gamma=1/(2\cdot10^9)$ and an absolute constant when every connected component is simply connected. **Theorem 2** treats arbitrary nonempty bounded planar open sets. Let $J$ be rotation through a right angle and let $b$ be the dimension of the orthogonal complement of $\nabla H^1_0(\Omega)\oplus J\nabla H^1(\Omega)$ in the space of square-integrable vector fields. The guaranteed shift is $\max\{1,\lceil c k^\gamma\rceil-b\}$, interpreted as one if $b$ is infinite. Section 7 proves that $b=0$ for simply connected components. Removing this correction for general planar sets remains open here.

## Proof guide

Section 2 places energy one in a hypothetical gap $\lambda_k<\mu_{k+G}$ by dilation. The rescaled volume is comparable to $k$. If $T$ is the trace norm of the weighted plane-wave operator in (2.6), the excess of Neumann levels at this energy is at least $C_d T^2/k$. A lower bound for $T$ of order $k^{(d-1)/d-\varepsilon}$ therefore gives the shift exponent $(d-2)/d-2\varepsilon$.

Sections 3 and 4 locate changes of the smoothed indicator near grid crossings and choose one frequency patch shared by many crossings. Section 5 applies [Gan, Guo and Wang, Theorem 2.1](https://doi.org/10.4310/cjm.240930233934) to select two cap directions at once. Section 6 uses separation of projected points within each top box and spherical decay between boxes to prove the trace bound.

Sections 7 and 8 handle short planar clusters by a vector field comparison, a weak Rellich identity and an average over spectral cutoffs. Sections 9 and 10 handle a long cluster by a single trace pairing. The proof adapts the angular selection method of [S. Wu, Section 2.3](https://arxiv.org/abs/2506.02650) and derives the sparse-set estimate from [Guth, Iosevich, Ou and Wang](https://doi.org/10.1007/s00222-019-00917-x) and [Wang and Wu](https://doi.org/10.1007/s00208-026-03520-7). Section 11 treats rounding and small indices in all dimensions.

Appendix A derives the comparison powers separately, using the parallel chords of [Wu and Peng, Section 3, Lemma 5](https://doi.org/10.5281/zenodo.25645216) and [Candy's bilinear restriction theorem](https://doi.org/10.1007/s00208-019-01841-4).

## Reproduction

The LaTeX source includes the bibliography. Run the following in this directory with Tectonic and Python 3.8 or later. Install SymPy in the active Python environment so that it is visible in isolated mode.

```sh
tectonic main.tex
python3 -I -B -W error verify.py
```

The script checks rational identities and polynomial signs. For $d=3+x$ with $x\ge0$ it writes $\gamma=((d-2)/d)y/(1+y)$ with $y>0$ to cover the entire open range. It checks the two latitude maps, the projection and trace losses, the bilinear exponents in Appendix A and the planar exponent calculations. It also checks the formal algebra of the weak Rellich identity.

Finite tests include all 4,348 nonconstant colorings of the $2\times2\times2$ and $3\times2\times2$ grids, 100 examples of the exterior quadratic form, Gram matrices, weighted positive indices, elimination with both spectral signs and rounding at repeated levels. The script checks only the indicated algebra and finite examples. The variational arguments and operator estimates rely on the analytic proofs in the manuscript and the cited harmonic analysis results.
