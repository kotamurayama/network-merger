# Table 5 | Consumer-surplus intervals

The estimates below come from searching over the eight entries of the cross-market matrix $X$. Separate arguments certify the three decimal places in the manuscript. Extra digits below describe the search results. The lower-bound proof is below. See [Certificates.md](Certificates.md) for the upper bounds.

| Pre-merger profile | Estimated infimum | Estimated supremum | Width |
|---|---:|---:|---:|
| Equal profiles | −0.4750000 | −0.0978897 | 0.3771103 |
| Unequal firm sizes | −0.5345236 | 0.0512985 | 0.5858221 |
| Product specialization | −0.5063049 | 0.0270599 | 0.5333648 |

The width increases by about **41.43%** under specialization, using unrounded estimates. Each firm still sells half of market B's total quantity. For the two concentrated profiles, the file `table5_matrices.csv` gives examples with both signs and strictly positive links. The equal-profile upper bound rules out consumer gains across the entire admissible set.

## Model and welfare

The inputs are in the example `ex:quantity-profiles-welfare-bounds`. Stack the rows of $Y$ into $q$ in product order $3,4,5,6$. Write

$$
A=I-2G_A,\qquad D=I-2G_B,\qquad
B=I-G_B-\operatorname{diag}(U,U),\qquad C=B^{-1},\qquad E=D^{-1}.
$$

Here $U$ is the within-firm demand block. Each merging product initially has markup 2 by the pricing first-order condition, so the new pricing pressure is $h=(1/5,1/5)^\top$ in A. Write $u=\Delta p_A$, $v=-\Delta p_B$, $s=\mathbf 1^\top u$ and $w=Bv$. Subtracting the pre-merger pricing conditions from the post-merger conditions gives

$$
Au=h+Xv,\qquad w=X^\top u.
$$

On the closure, $X\ge 0$ and $A-4XEX^\top\succeq 0$ by the Schur complement. The coefficient matrix of the pricing system is the average of the demand matrix after a sign change in B and a positive definite block diagonal matrix of own-firm demand slopes. Hence it stays positive definite on the closure. Its nonpositive off-diagonal entries imply a nonnegative inverse, so $u,v,w\ge 0$. The solution is continuous. Mixing any closure point with a small strictly positive feasible matrix approaches it from the interior.

Using $u^\top Au=s/5+w^\top Cw$ in the midpoint formula gives

$$
\Delta CS=-\frac{19}{20}s+q^\top v-\frac14 v^\top(3B-D)v.
$$

## Exact infima

Define $R=4E-C$ and $J=(3C-CDC)/4$. Let $r,c,j$ denote the common diagonal entries of $R,C,J$, respectively. The Schur inequality evaluated at $u$ gives $w^\top Rw\le s/5$. Also $u^\top Au\ge 2s^2/5$, so

$$
s\le f(w^\top Cw),\qquad f(t)=\frac{1+\sqrt{1+40t}}{4}.
$$

The function `lower_certificate` checks with exact rational arithmetic that $R$ is entrywise between 0 and $r$, that $C\le cR/r$ and $J\le jR/r$ entrywise, and that $r,c,j>0$. Set $z=\sqrt{w^\top Rw/r}$. Nonnegativity of $w$ implies

$$
\mathbf 1^\top w\ge z,\qquad
5rz^2\le s\le f(cz^2),\qquad
w^\top Jw\le jz^2.
$$

Consequently $0\le z\le z_*=\sqrt{(1+c/r)/(10r)}$. Substitution yields

$$
\Delta CS\ge -\frac{19}{20} f(cz^2)+\min_i(Cq)_i\,z-jz^2 .
$$

The right side is concave in $z$ because $\sqrt{1+40cz^2}$ is convex. Its minimum occurs at 0 or $z_*$. At zero, choose $X=0$. At $z_*$, choose an index $i$ minimizing $(Cq)_i$, take $w=z_*e_i$, $s=f(cz_*^2)=5rz_*^2$, $u=(s/2)\mathbf 1$, and $X=\mathbf 1w^\top/s$. The pricing equations hold, and the Schur complement has eigenvalues 0 and $6/5$. These two closure points attain the two endpoint values, proving the infimum formula.

## Admissibility and quantity concentration

The manuscript's sufficient threshold is $\sqrt{1/40}<1/4$. A direct check also follows from the preceding bounds. Cauchy–Schwarz gives $v_i\le\sqrt{c\,w^\top Cw}\le cz_*<0.21$. In A, $\Delta q_A=(-h+Xv)/2\ge-0.1$ componentwise. In B, $\Delta q_B=-(2B-D)v/2\ge-v/2$. All post-merger quantities are positive.

The pre-merger first-order conditions determine positive markups $\mu$. Set each cost to $1+\max_i\mu_i$, take $p^{\mathrm{pre}}=\mu+\mathbf c$ and recover demand intercepts from the pre-merger demand equations. Intercepts are positive since the sum of negative off-diagonal entries in each row of $I-2G$ is at least $-0.3$ and the largest pre-merger price is less than twice the smallest. Both price vectors are positive. The strictly concave firm objectives then make these solutions equilibria for every admissible $X$.

For two firms, a doubly stochastic transformation is a convex combination of the original and swapped rows. The script solves for the mixing weight and checks all four entries exactly. Each concentrated profile averages to equal profiles, and neither concentrated profile averages to the other.

## Numerical search and independent checks

For a nonnegative direction $K$ whose eight entries sum to one, let $n^2$ be the largest generalized eigenvalue of $(4KEK^\top,A)$. Parameterizing $X=\rho K/n$ for $0\le\rho\le 1$ covers the closure. The optimizer can vary all eight entries independently, subject to feasibility. Each endpoint search uses SLSQP with analytic gradients, tolerance $10^{-13}$, at most 300 iterations per start and initial radius $0.99$. The starts include all 15 nonempty column subsets and eight additional asymmetric directions from seed 20261222.

For each selected matrix, `direct` reconstructs the original equilibria from levels and checks the midpoint surplus independently. The closure check allows a minimum eigenvalue as small as $-10^{-10}$ for floating-point noise. Each strict witness mixes the candidate with weight $10^{-6}$ on the matrix with every entry equal to 0.01, then rounds each link to nine decimal places. The script checks strict positivity, the Schur complement, post-merger output and surplus again using exact fractions. Search results can differ in their matrix entries when several matrices give the same surplus.

