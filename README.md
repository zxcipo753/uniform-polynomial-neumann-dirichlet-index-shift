# Uniform polynomial growth of the Neumann–Dirichlet index shift

Peiwei Wu and Qian Peng  
December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Citation metadata](CITATION.cff)

## The comparison

For a nonempty bounded open set $\Omega\subset\mathbb R^d$, let $\lambda_j$ and $\mu_j$ be the variational levels of the Dirichlet and Neumann Laplacians. Both indices start at one, with $\mu_1=0$. Theorem 1 gives

$$
\mu_{k+\lceil c k^\gamma\rceil}(\Omega)\le \lambda_k(\Omega)
\qquad (k\ge1).
$$

The same positive constant $c$ works for all sets and all indices in each row, for fixed dimension and exponent. The boundary may be irregular and the Neumann form embedding need not be compact.

| Dimension | Class of bounded open sets | Admissible $\gamma$ |
| --- | --- | --- |
| $2$ | Each component simply connected | $1/(2\cdot10^9)$ |
| $3$ | All | $1/10$ |
| $4$ | All | $1/4-\varepsilon$ for $0<\varepsilon<1/4$ |
| $d\ge5$ | All | $\left((d+2)/(d-2)+3/(d-1)\right)^{-1}$ |

For $d=5$, [Wu and Peng, §11, Proposition 9, p. 19](https://doi.org/10.5281/zenodo.25645216) give a shift of at least $j+1$ for every integer $j\ge1$ with $k\ge3200(7/5)^{5/2}j^6$. Theorem 1 improves the resulting uniform lower bound from order $k^{1/6}$ to order $k^{12/37}$ on the same class of bounded open sets.

Theorem 2 treats arbitrary planar sets with a correction. Let $J$ be rotation through a right angle and let $b$ be the dimension of the orthogonal complement of $\nabla H^1_0(\Omega)\oplus J\nabla H^1(\Omega)$ in the space of square-integrable vector fields. The guaranteed shift is $\max\{1,\lceil c k^\gamma\rceil-b\}$, interpreted as one if $b$ is infinite. Section 4 proves that $b=0$ for simply connected components.

Uniform growth without this correction for all planar open sets remains open here, as does the order $k^{1-1/d}$ in [Freitas and Gama, Conjecture 1](https://arxiv.org/abs/2405.18079).

## Proof guide

Section 2 rescales a hypothetical reverse gap and obtains a lower bound on Fourier mass from the low Dirichlet modes. Section 3 uses the parallel chords of [Wu and Peng, §3, Lemma 5, p. 5](https://doi.org/10.5281/zenodo.25645216) and proves the required weighted version. [Candy's bilinear restriction theorem](https://doi.org/10.1007/s00208-019-01841-4) controls each layer. Retaining a factor of at least $D^{1/2}$ in the bound on short chords of length comparable to $D$ gives the stated higher-dimensional exponent using a strict interior choice of the restriction exponent.

Sections 4 and 5 handle short planar clusters by a vector field comparison, a weak Rellich identity and an average over spectral cutoffs. Sections 6 and 7 handle a long cluster by a single trace pairing. The proof adapts the angular selection method of [S. Wu, Section 2.3](https://arxiv.org/abs/2506.02650) and derives the sparse-set estimate from [Guth, Iosevich, Ou and Wang](https://doi.org/10.1007/s00222-019-00917-x) and [Wang and Wu](https://doi.org/10.1007/s00208-026-03520-7). All specialized harmonic analysis estimates used as external theorems are published. Section 8 treats rounding and small indices.

## Reproduction

The source uses standard LaTeX packages and includes its bibliography. With Tectonic, Python 3.8 or later, and SymPy installed, run the following commands in this directory.

```sh
tectonic main.tex
python3 -B verify.py
```

The script checks the exponent formulas symbolically over the full parameter ranges. In particular, it substitutes $d=5+x$ with $x\ge0$ for the higher-dimensional case and $\varepsilon=y/(4+4y)$ with $y>0$ for dimension four. It checks polynomial coefficients after clearing denominators of known sign. For dimension two it checks the losses in the spectral windows, the two-ends and packet estimates, the strip covering, and the final pairing.

The other checks concern formal differential identities and finite examples of Gram matrices, weighted positive indices, elimination with both spectral signs, and repeated levels. In the 24-direction example the second weight raises the positive index from two to eight. These tests do not certify the analytic arguments, the cited theorems or arbitrary domains. No formal proof assistant is required.
