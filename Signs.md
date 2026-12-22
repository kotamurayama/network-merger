# Insider markup signs in Tables 1 and 2

Both tables report symbolic signs. All twelve insider signs and the outsider directions described in the text follow from the first-order conditions, conditional on equilibrium existence. The numerical examples below are additional checks provided by the replication code.

## A common calculation

Put the insiders first, followed by the outsider. Let the three links in this order be $g_{12}=g$, $g_{13}=a$, $g_{23}=-b$ with $a,b>0$.

| Table and source label | Product order | $g$ | $a$ | $b$ |
|---|---|---|---|---|
| 1 · `tab:balanced-complement-signs` | 1, 3, 2 | $-\beta_1$ | $\alpha$ | $\beta_2$ |
| 2 · `tab:system-component-substitute-signs` | 1, 2, 3 | $\alpha_1$ | $\alpha_2$ | $\beta$ |

Measure markups in units of the second insider's positive pre-merger markup. Initial markups are $(r,1,t)$ and initial quantities are half these values by the singleton first-order conditions. Let $(x,y,z)$ be price changes in these units. Costs are fixed.

The script differentiates the owners' profits using the linear demand in the paper. The outsider's condition gives $z=ax-by$. Eliminating $z$ leaves

$$
A x+C y=g,\qquad C x+B y=gr,
\qquad A=1-a^2,\quad B=1-b^2,\quad C=ab-2g.
$$

Write $D=AB-C^2$. The full coefficient matrix is the average of $I-2G$ and its block diagonal part under post-merger ownership. Both are positive definite by the model assumptions, so the displayed Schur complement is positive definite and $D>0$. Strict concavity in each firm's own prices makes a feasible stationary point optimal.

$$
x=\frac{g(B-Cr)}{D},\qquad y=\frac{g(Ar-C)}{D}.
$$

When $C>0$, the thresholds are $L=C/A$ and $U=B/C$, with $U-L=D/(AC)>0$. The signs follow from $U-r$ and $r-L$, multiplied by the sign of $g$. At $L$ the changes are $(g/A,0)$ and at $U$ they are $(0,g/C)$. In either reversal region the outsider follows the first insider. When $C\leq 0$ in Table 2, both insiders raise prices. In Table 1's footnote, merging the substitutes makes both outsider links negative. Replacing $a$ by $-a$ then gives $C<0$ for $g>0$.

For Table 1 the reference to the higher initial markup also holds in raw units. Positive definiteness implies $(2|g|+4ab)^2<(1-4a^2)(1-4b^2)$ by taking the Schur complement of the outsider in $I-2G$. Thus $C<\min(A,B)$ and $L<1<U$.

## Feasibility of the reversal regions

For fixed Table 2 links with $C>0$, positive definiteness alone need not make each reversal attainable. Let costs, intercepts and the outsider's initial markup vary. A feasible ratio exists below $L$ exactly when $ab>g(3-2a^2)$. A feasible ratio exists above $U$ exactly when $ab>g(3-2b^2)$.

To see the first claim, the first insider's post-merger quantity $q_1=(r+x)/2-g(1+y)$ is affine in $r$. At zero it equals

$$
-\frac{g}{2D}\left[B(2A-1)-2C(C+g)\right]<0,
$$

since $a,b<1/2$ and $0<C<C+g<ab<1/4$. At $L$ it is $[ab-g(3-2a^2)]/(2A)$. The second insider's quantity there is $1/2-g(C+g)/A>0$. Continuity therefore gives the lower-region criterion. Swapping insiders and using the reciprocal ratio gives the upper-region criterion. For instance, $a=b=1/5$ and $g=1/60$ satisfy positive definiteness and $C>0$ but fail both criteria.

Whenever the insider quantities are strictly positive, choose the initial outsider markup large enough to keep its post-merger sales positive. The changes are independent of this markup. To support positive prices and intercepts, choose $v$ minimizing $v^\top(I-2G)v/2-\mathbf 1^\top v$ over $v\geq\mathbf 1$. The first-order conditions imply $(I-2G)v\geq\mathbf 1$. For sufficiently large $k$, costs $c=kv$ and intercepts $\theta=q^{\mathrm{pre}}+(I-2G)(c+\mu^{\mathrm{pre}})/2$ work in both regimes.

## Supplemental checks with exact fractions

The script also solves the two ownership regimes for each of three ratios per table. All six cases have positive prices, quantities, intercepts and costs. Each uses unit costs, outsider markup one, and insider markups $(|g|,1)$, $(1,1)$ or $(1,|g|)$.

| Table | $(g,a,b)$ | Lower and upper thresholds | Ratios tested |
|---|---|---|---|
| 1 | $(-1/10,1/5,1/10)$ | $11/48$, $9/2$ | $1/10$, $1$, $10$ |
| 2 | $(1/100,1/5,1/5)$ | $1/48$, $48$ | $1/100$, $1$, $100$ |
