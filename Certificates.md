# Table 5 | Certifying the reported precision

The optimization uses eight unknown cross-market links. This note bounds the supremum without assuming that the maximizing network is symmetric, unique or interior. The functions `upper_enclosure` and `run_certificates` in `verify.py` compute the enclosures below using exact arithmetic. The notebook includes both functions under “Table 5 · Global bounds”. The search estimates in [Bounds.md](Bounds.md) play no role in the inequalities.

| Quantity profile | Enclosure of supremum | Enclosure of width |
|---|---:|---:|
| Equal profiles | [−0.0978897378, −0.0978897375] | [0.3771102622, 0.3771102625] |
| Unequal firm sizes | [0.0512985178, 0.0513156162] | [0.5858220922, 0.5858391907] |
| Product specialization | [0.0269108588, 0.0271654051] | [0.5332157748, 0.5334703212] |

Every interval lies inside one rounding bin. Dividing opposite endpoints of the last and first width intervals, using the exact bounds, puts the increase from specialization between **41.3951% and 41.4627%**. This verifies the reported 41%. These intervals enclose deterministic quantities.

## A short proof of consumer harm with equal profiles

Use the notation of [Bounds.md](Bounds.md). Since $Au=h+Xv$ and $X,v\ge0$, $s\ge1/2$. Put $z=\mathbf 1^\top v$. Evaluate the positive semidefinite matrix $I-2G(X)$ on $(u,-2v)$. Substituting $X^\top u=Bv$ gives

$$
v^\top(7B-4D)v\le s/5.
$$

The matrix on the left is positive definite and has eigenvalue $14/5$ along the vector of ones. Orthogonal projection gives $(14/5)z^2/4\le s/5$. Hence $z\le\sqrt{2s/7}\le 2s/\sqrt 7$. As $3B-D$ is positive definite, the midpoint formula yields

$$
\Delta CS\le -\frac{19s}{20}+\frac54 z
\le \left(-\frac{19}{20}+\frac{5}{2\sqrt 7}\right)s<0 .
$$

This holds on the full closure. It settles the sign even if the numerical optimization is skipped.

## Two bounds on the aggregate price increase

The two Schur complements of the demand restriction give $A\succeq 4X D^{-1} X^\top$ and $D/4\succeq X^\top A^{-1}X$. The first, evaluated on $u$, implies

$$
s\ge 5v^\top(4BD^{-1}B-B)v .
$$

For the second, choose any fixed $y\ge 0$. Since $X^\top A^{-1}X$ is entrywise nonnegative and $v\ge 0$,

$$
\frac{(v+y)^\top D(v+y)}{4}
\ge v^\top X^\top A^{-1} Xv
=(Au-h)^\top A^{-1}(Au-h)
=\frac1{10}-\frac{s}{5}+v^\top Bv .
$$

Thus $s\ge 1/2+5v^\top Bv-5(v+y)^\top D(v+y)/4$. The shift can tighten the inequality when some components of $Dv$ are negative.

## Completing the square

Put weight $t$ on the first lower bound for $s$ and $1-t$ on the second. Write $q$ for the four initial quantities in B. Substitution in the welfare formula gives $\Delta CS\le k+\ell^\top v-v^\top Mv$, with

$$
M=\frac{3B-D}{4}+\frac{19}{4}
\left[t(4BD^{-1}B-B)+(1-t)(B-D/4)\right],
$$

$$
\ell=q+\frac{19}{8}(1-t)Dy,\qquad
k=-\frac{19}{20}(1-t)\left(\frac12-\frac54 y^\top Dy\right).
$$

The code checks $M\succ0$. Maximizing over all real $v$ gives the upper bound $k+\ell^\top M^{-1}\ell/4$. The table supplies rational parameters for this inequality. They were chosen by approximately minimizing this last expression and rounding to four decimals. Every $t\in[0,1]$ and $y\ge0$ satisfying the matrix test yields a valid bound.

| Profile | $t$ | Shift on products with initial quantity 0.25 |
|---|---:|---:|
| Equal profiles | 0.2369 | 0 |
| Unequal firm sizes | 0.3738 | 0.0160 |
| Product specialization | 0.3548 | 0.0088 |

The shift is zero on all other products. To obtain a lower bound on the supremum, let $d$ indicate the products with the largest initial quantity in B, ties included. Evaluate welfare at the closure point

$$
X=\mathbf 1_2 d^\top\sqrt{\frac{1}{10\,d^\top D^{-1}d}} .
$$

The code checks its Schur complement and solves for $u,v$ exactly. Continuity justifies this comparison even when a boundary point cannot occur in the open domain. The lower endpoints for welfare are derived separately in [Bounds.md](Bounds.md). Outward decimal rounding in `table5_certificates.csv` follows the exact comparisons.
