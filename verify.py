"""A Network Approach to Merger Analysis | Numerical replication

Paper by Kota Murayama. Source snapshot dated 22 December 2026.
Run python verify.py to generate a fresh set of results.
The accompanying notes derive the sign tests and the global welfare bounds.
"""


# Setup
# The only external libraries are NumPy, SciPy and SymPy. All inputs and checks are in the cells below.

import argparse
import csv
from dataclasses import dataclass
from itertools import product
from pathlib import Path
import platform
import sys
import traceback

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.optimize import minimize
import sympy as sp


# Demand, ownership and equilibrium
# Solve in price levels. Evaluate consumer utility net of expenditure and compare it with the midpoint formula.

R = sp.Rational
half = R(1, 2)


def vec(*values):
    """Parse printed decimals as fractions, without any floating-point inputs."""
    return sp.Matrix([R(str(x)) for x in values])


def network(n, split, edges, weak="0"):
    """Symmetric links keyed by one-based product numbers. A precedes B."""
    g = sp.zeros(n)
    for i in range(n):
        for j in range(i + 1, n):
            default = -R(weak) if i < split <= j else R(weak)
            g[i, j] = g[j, i] = R(edges.get((i + 1, j + 1), default))
    return g


def ownership(n, pair=None):
    """The mask includes the diagonal and both orientations of each own link."""
    mask = sp.eye(n)
    if pair:
        i, j = pair
        mask[i-1, j-1] = mask[j-1, i-1] = 1
    return mask


@dataclass
class State:
    p: sp.Matrix
    q: sp.Matrix
    mu: sp.Matrix
    cs: sp.Expr
    valid: bool


def equilibrium(g, theta, c, pair=None):
    """Solve in prices and evaluate utility net of expenditure.

    Demand is theta - T p. If W retains within-firm entries of T, profit
    gradients are q - W (p - c). The own Hessians are -2 T_ff.
    """
    t = sp.eye(g.rows)/2 - g
    w = t.multiply_elementwise(ownership(g.rows, pair))
    p = (t + w).inv() * (theta + w*c)
    q = theta - t*p
    mu = p - c
    cs = (2*theta - q).dot((2*t).inv()*q) - p.dot(q)
    valid = (g == g.T and all(z == 0 for z in g.diagonal())
             and t.is_positive_definite and (t+w).is_positive_definite
             and min(*theta, *c, *p, *q) > 0 and q == w*mu)
    return State(p, q, mu, cs, bool(valid))


@dataclass
class Effect:
    pre: State
    post: State
    dp: sp.Matrix
    dmu: sp.Matrix
    parts: sp.Matrix
    cs: sp.Expr


def merger(g, theta, c, pair=(1, 2), new_cost=None):
    """All cases handled here start with separate ownership."""
    if new_cost is None:
        new_cost = c
    pre = equilibrium(g, theta, c)
    post = equilibrium(g, theta, new_cost, pair)
    dp = post.p - pre.p
    parts = -(pre.q + post.q).multiply_elementwise(dp)/2
    return Effect(pre, post, dp, post.mu - pre.mu, parts, post.cs - pre.cs)


def validate(case, name, effect, g, pair, test):
    """Check levels against the virtual network and welfare against the midpoint."""
    a, b = effect.pre, effect.post
    dc = effect.dp - effect.dmu
    dv = g.multiply_elementwise(ownership(g.rows, pair))
    predicted = (sp.eye(g.rows)-g-dv).inv() * (dv*a.mu - (sp.eye(g.rows)/2-g)*dc)
    test(case, name + " | equilibrium", a.valid and b.valid,
         f"Exact FOCs, positive definite matrices, positive inputs and outcomes. "
         f"Minimum p {float(min(*a.p,*b.p)):.8g}, minimum q {float(min(*a.q,*b.q)):.8g}.")
    test(case, name + " | changes", predicted == effect.dmu and sum(effect.parts) == effect.cs,
         "Price solution vs. markup propagation, utility vs. midpoint. Exact arithmetic.")


# Network illustrations
# Check the structure of the schematic figures and the partial divestiture.

def run_schematics(check, test, out):
    a, b, c = sp.symbols("alpha beta1 beta2", positive=True)
    g = sp.Matrix([[0, a, -b], [a, 0, -c], [-b, -c, 0]])
    g_sys = sp.Matrix([[0, a, b], [a, 0, -c], [b, -c, 0]])

    def edges(x):
        return x[0, 1], x[0, 2], x[1, 2]

    def pattern(x):
        return tuple(sp.sign(w) for w in edges(x))

    def virtual(x, owners):
        return sp.Matrix(x.rows, x.cols,
                         lambda i, j: x[i, j]*(1 + int(owners[i] == owners[j])))

    patterns = [pattern(x) for x in (g.applyfunc(abs), -g.applyfunc(abs), g, g_sys)]
    test("Other", "Figs. 1-3 | three-product networks",
         patterns == [(1, 1, 1), (-1, -1, -1), (1, -1, -1), (1, 1, -1)]
         and sp.prod(pattern(g)) == sp.prod(pattern(-g_sys)) == 1,
         "Balanced and system-component triangles have two and one negative links, respectively.")
    test("Other", "Fig. 4 | ownership", edges(virtual(g, (1, 1, 2))) == (2*a, -b, -c),
         "Only the 1-2 edge doubles in magnitude.")
    # Ordinal comparisons only. The figure denotes weak and strong links by line thickness.
    links_j, links_k = [0, 1], [1, 0]
    aligned = [sorted(x, reverse=True) for x in zip(links_j, links_k)]
    test("Other", "Fig. 5 | common neighbors", aligned == [[1, 0], [1, 0]],
         "Neighbors i and r. The stronger link goes to j in each pair.")
    pre, post = virtual(g, (1, 2, 1)), virtual(g, (1, 1, 1))
    simplified = pre + sp.Matrix([[0, a, 0], [a, 0, 0], [0, 0, 0]])
    test("Other", "Fig. 7 | omitted internalization",
         edges(post) == (2*a, -2*b, -2*c) and edges(simplified) == (2*a, -2*b, -c),
         "Only the 2-3 link differs between post-merger networks.")
    links = sp.symbols("g12 g13 g14 g23 g24 g34")
    graph = sp.zeros(4)
    for (i, j), x in zip([(i, j) for i in range(4) for j in range(i+1, 4)], links):
        graph[i, j] = graph[j, i] = x
    change = virtual(graph, (1, 1, 2, 2))-virtual(graph, (1, 1, 1, 2))
    bundle = sp.Matrix([-links[1], -links[3], 0, links[5]])
    unit = sp.eye(4)[:, 2]
    test("Other", "Section 6.1 | divestiture",
         change == unit*bundle.T + bundle*unit.T and change.rank() == 2,
         "The update removes links 1-3 and 2-3 from common ownership and adds 3-4.")


# Tables 1 and 2 · Insider signs
# Differentiate profit and verify the threshold formulas, sign regions and ties. Additional parameter choices illustrate feasibility.

def _network(g, a, b):
    # Order the products as first insider, second insider, outsider.
    return sp.Matrix([[0, g, a], [g, 0, -b], [a, -b, 0]])


def _changes():
    """Derive price changes from the two post-merger profit functions."""
    g, a, b, r, t = sp.symbols("g a b r t", real=True)
    d = sp.Matrix(sp.symbols("d1 d2 d3"))
    initial = sp.Matrix([r, 1, t])  # normalize by the second insider's markup
    demand = sp.eye(3) - 2 * _network(g, a, b)
    q = (initial - demand * d) / 2  # singleton pre-merger FOCs and linear demand
    profit = (initial + d).multiply_elementwise(q)
    owners = [profit[0] + profit[1], profit[0] + profit[1], profit[2]]
    foc = [sp.diff(total, price) for total, price in zip(owners, d)]
    h, rhs = sp.linear_eq_to_matrix([-f for f in foc], *d)
    delta = (h.inv() * rhs).applyfunc(sp.cancel)
    return g, a, b, r, h, demand, delta


def _zero(expr):
    return sp.cancel(expr) == 0


def _witness(case, g, a, b, expected, test):
    """Supplementary rational examples, separate from the manuscript's signs."""
    network = _network(g, a, b)
    demand = sp.eye(3) - 2 * network
    costs = sp.ones(3, 1)
    own = sp.zeros(3)
    own[0, 1] = own[1, 0] = g
    post = sp.eye(3) - network - own
    ratios = [(abs(g), 1), (1, 1), (1, abs(g))]
    for region, (u, v), signs in zip(("low", "middle", "high"), ratios, expected):
        pre = sp.Matrix([u, v, 1])
        theta = (pre + demand * (pre + costs)) / 2
        mu = post.inv() * (theta - demand * costs / 2)
        q = theta - demand * (mu + costs) / 2
        cutoff = a * b - 2 * g
        lo, hi = cutoff / (1 - a*a), (1 - b*b) / cutoff
        ratio = sp.Rational(u, v)
        inside = {"low": ratio < lo, "middle": lo < ratio < hi, "high": ratio > hi}
        observed = tuple(sp.sign(z) for z in mu - pre)
        ok = (inside[region] and demand.is_positive_definite
              and all(z > 0 for z in [*theta, *pre, *q, *(mu + costs)])
              and q - mu / 2 + own * mu == sp.zeros(3, 1)
              and observed[:2] == signs and (region == "middle" or observed[2] == observed[0]))
        test(case, f"Feasible illustration, {region} ratio", bool(ok),
             f"Supplementary check. Ratio {ratio}, minimum post quantity {min(q)}, "
             f"signs in insider-insider-outsider order {observed}.")


def run_signs(check, test, out):
    """Check the two tables symbolically and test feasibility at rational points."""
    g, a, b, r, h, demand, delta = _changes()
    x, y, z = delta
    A, B, C = 1 - a*a, 1 - b*b, a*b - 2*g
    det = A*B - C*C
    lo, hi = C/A, B/C
    # Identities valid for either ordering. Positive definiteness and the
    # resulting strict threshold order are justified in Signs.md.
    own_blocks = sp.diag(demand[:2, :2], 1)
    valid = (2*h == demand + own_blocks and _zero(h.det() - det)
             and _zero(z - a*x + b*y) and _zero(hi - lo - det/(A*C)))
    q1 = (r + x) / 2 - g * (1 + y)
    q2 = ((1 + y) / 2 - g * (r + x))
    # The footnote to T1 also discusses merging the two substitutes.
    # Relabel them as the two insiders and reverse the sign of their first
    # link to the outsider, so both outsider links are now negative.
    test("T1", "Balanced substitute merger in the footnote",
         _zero((det*x).subs(a, -a) - g*(B + (a*b + 2*g)*r))
         and _zero((det*y).subs(a, -a) - g*(A*r + a*b + 2*g)),
         "For g > 0 and both outsider links negative, both insider numerators are positive.")
    test("T2", "Nonpositive cross term, including zero",
         _zero(det*x - g*(B - C*r)) and _zero(det*y - g*(A*r - C)),
         "For g > 0 and C <= 0 both numerators are positive for every positive ratio.")
    test("T2", "Post-merger feasibility at reversal thresholds",
         _zero(q1.subs(r, lo) - (a*b - g*(3 - 2*a*a))/(2*A))
         and _zero((q2/r).subs(r, hi) - (a*b - g*(3 - 2*b*b))/(2*B))
         and _zero(q1.subs(r, 0) + g*(B*(2*A-1) - 2*C*(C+g))/(2*det))
         and _zero(q2.diff(r) + g*(A*(2*B-1) - 2*C*(C+g))/(2*det)),
         "The sign table is conditional on equilibrium existence. See Signs.md.")
    # In each row, first compute signs using the distances from the two
    # thresholds. The reported signs are used only for the comparison.
    left, right = sp.symbols("left right", positive=True)
    # Ordered pairs represent (hi - r, r - lo).
    offsets = [(left+right, -right), (left, right), (-left, left+right)]
    R = sp.Rational
    ga, aa, bb = R(1, 60), R(1, 5), R(1, 5)
    test("T2", "Reversals can be infeasible despite positive cutoffs",
         bool((sp.eye(3) - 2 * _network(ga, aa, bb)).is_positive_definite
              and aa*bb > 2*ga and aa*bb <= ga*(3 - 2*aa**2)
              and aa*bb <= ga*(3 - 2*bb**2)),
         "Supplementary check with g = 1/60 and a = b = 1/5. See Signs.md.")
    cases = [
        ("T1", (1, 3, 2), -1, [(-1, 1), (-1, -1), (1, -1)],
         (R(-1, 10), R(1, 5), R(1, 10))),
        ("T2", (1, 2, 3), 1, [(1, -1), (1, 1), (-1, 1)],
         (R(1, 100), R(1, 5), R(1, 5))),
    ]
    for case, products, direction, reported, inputs in cases:
        factor = (_zero(det*x - g*C*(hi-r)) and _zero(det*y - g*A*(r-lo)))
        test(case, "FOC solution and threshold order", valid and factor,
             f"Products {products}. Strictly ordered roots when C > 0. See Signs.md.")
        test(case, "Threshold ties", _zero(y.subs(r, lo)) and _zero(x.subs(r, hi))
             and _zero(x.subs(r, lo) - g/A) and _zero(y.subs(r, hi) - g/C),
             "The second insider is unchanged at the lower threshold and the first at the upper.")
        for region, pair, target in zip(("low", "middle", "high"), offsets, reported):
            computed = tuple(direction * sp.sign(v) for v in pair)
            test(case, f"Insider signs, {region} ratio", valid and factor and computed == target,
                 f"Reported {target}, derived {computed}. Conditional on feasible equilibria.")
            if region != "middle":
                test(case, f"Outsider sign, {region} ratio",
                     valid and factor and computed[0] == -computed[1] == target[0],
                     f"Product {products[2]} follows product 1 because z = a*x - b*y.")
        _witness(case, *inputs, reported, test)


# Tables 3, 4, 6, 7 and 8 · Numerical examples
# Use rational arithmetic for the five examples with fully specified links or a finite set of candidate networks.

def change(a, b):
    return 100*(abs(b/a) - 1)


def compare(check, case, prefix, columns, printed, calculated):
    if len(columns) != len(printed) or len(printed) != len(calculated):
        raise ValueError("Incomplete row in " + prefix)
    for key, old, new in zip(columns, printed, calculated):
        check(case, prefix + " | " + key, old, new)


def sorting_networks():
    # The two unchanged edges 12 and 35 are read from Fig. 6.
    g = network(5, 2, {(1, 2): ".2", (1, 3): "-.2", (2, 5): "-.2",
                       (4, 5): ".2"}, ".01")
    sorted_g = g.copy()
    for i in (0, 1, 3):
        x, y = sorted((g[i, 2], g[i, 4]), key=abs, reverse=True)
        sorted_g[i, 2] = sorted_g[2, i] = x
        sorted_g[i, 4] = sorted_g[4, i] = y
    return g, sorted_g


def sorting(check, test, out):
    gs = sorting_networks()
    c = 4*sp.ones(5, 1)
    theta = vec("3.10", "3.10", "3.95", "2.05", "3.00")
    effects = [merger(g, theta, c) for g in gs]
    right = network(5, 2, {(1, 2): ".2", (1, 3): "-.2", (2, 3): "-.2",
                           (3, 4): ".2"}, ".01")
    test("T3", "Fig. 6 and strict joint sorting", gs[1] == right and
         abs(gs[0][0, 2]) > abs(gs[0][0, 4]) and abs(gs[0][1, 2]) < abs(gs[0][1, 4])
         and sum(gs[0][:2, 2:]) == sum(gs[1][:2, 2:])
         and sum(gs[0][2:, 2:]) == sum(gs[1][2:, 2:]),
         "All ten weights per panel checked by sorting the links of 3 and 5.")
    for label, g, e in zip(("G", "G prime"), gs, effects):
        validate("T3", label, e, g, (1, 2), test)
        for i in range(5):
            check("T3.text", f"{label} product {i+1} | initial markup", "1", e.pre.mu[i])
            check("T3.text", f"{label} product {i+1} | initial quantity", "0.5", e.pre.q[i])
    for market, rows, printed, sign in [
        ("A", slice(0, 2), ["0.723", "0.777", "7.5"], 1),
        ("B", slice(2, 5), ["-0.183", "-0.214", "17.1"], -1)]:
        x, y = [sum(e.dmu[rows]) for e in effects]
        compare(check, "T3", market, ["G", "G prime", "magnitude change (%)"],
                printed, (x, y, change(x, y)))
        test("T3", market + " | amplification", sign*y > sign*x > 0,
             "Aggregate markups, computed before rounding.")

    # With affine intercepts the unique solutions are affine in eta.
    rows = []
    for j in range(3):
        eta = R(j, 5)
        row = []
        for k, g in enumerate(gs):
            q = sp.ones(5, 1)/2 + (-1)**k * eta*vec(0, 0, -1, 0, 1)
            th = 2*q + c/2 - g*(2*q+c)
            effect = merger(g, th, c)
            label = f"eta={float(eta)}, panel {k+1}"
            validate("T4", label, effect, g, (1, 2), test)
            test("T4", label + " | quantity calibration and changes",
                 effect.pre.q == q and effect.dmu == effects[k].dmu and
                 effect.pre.mu[:2] == [1, 1] and effect.cs < 0,
                 f"Minimum intercept {float(min(th)):.8g}. Insiders' initial markups equal one.")
            row.append(effect)
        rows.append(row)
    targets = [["-0.240", "-0.256", "6.7"], ["-0.239", "-0.226", "-5.7"],
               ["-0.238", "-0.195", "-18.3"]]
    gaps = []
    for j, (row, target) in enumerate(zip(rows, targets)):
        x, y = [e.cs for e in row]
        gaps.append(y-x)
        compare(check, "T4", f"eta={j/5}", ["G", "G prime", "magnitude change (%)"],
                target, [x, y, change(x, y)])
    root = -R(2, 5)*gaps[0]/(gaps[2]-gaps[0])
    dp = rows[0][1].dp
    test("T4", "Strict reversal over the full interval", gaps[0] < 0 < gaps[2]
         and 2*gaps[1] == gaps[0]+gaps[2] and dp[2] < min(dp[3], dp[4], 0),
         f"Affine gap. Unique crossing eta={float(root):.12f}. "
         f"Product 3 has the largest sorted price cut ({float(dp[2]):.9f}).")


def rankings(check, test, out):
    g = network(6, 4, {(1, 2): ".2", (3, 4): ".2", (1, 5): "-.18", (2, 5): "-.18",
                       (3, 6): "-.18", (4, 6): "-.18"}, ".01")
    q0 = vec(".6", ".6", ".55", ".55", 1, ".15")
    c = 3*sp.ones(6, 1)
    theta = vec("2.711", "2.711", "2.34", "2.34", "5.061", "3.31")
    perm = [2, 3, 0, 1, 5, 4]
    sizes = [84, 84, 81, 81, 100, 70]
    test("T6", "Fig. 8 | symmetric pairs and node ordering", g.extract(perm, perm) == g
         and all(sp.sign(q0[i]-q0[j]) == sp.sign(sizes[i]-sizes[j])
                 for i, j in product(range(6), repeat=2)),
         "Swap the merging pairs and their close complements.")
    results = []
    for pair in [(1, 2), (3, 4)]:
        e = merger(g, theta, c, pair)
        validate("T6", str(pair), e, g, pair, test)
        q = e.pre.q
        i, j = [x-1 for x in pair]
        total = sum(q[:4])
        shares = [x/total for x in q[:4]]
        new = shares.copy()
        new[i] += new[j]
        new[j] = 0
        dh = sum(x*x for x in new)-sum(x*x for x in shares)
        # Derivative of the price solution when new internalization varies from 0 to 1.
        pressure = sp.zeros(6, 1)
        pressure[i], pressure[j] = g[i, j]*e.pre.mu[j], g[i, j]*e.pre.mu[i]
        first = -q.dot((sp.eye(6)-g).inv()*pressure)
        mult = (sp.eye(6)-g).inv()*q
        hhi_first = -g[i, j]*dh*total**2*(mult[i]/q[i]+mult[j]/q[j])
        test("T6", str(pair)+" | calibration and approximation",
             q == q0 and dh == 2*q[i]*q[j]/total**2 and first == hhi_first,
             "All six initial quantities, HHI identity and first-order formula agree exactly.")
        results.append((dh, first, e.cs, sum(e.parts[:4]), sum(e.parts[4:])))
    for pair, row, target in zip(["1+2", "3+4"], results,
            [["0.136", "-0.286", "-0.353"], ["0.114", "-0.316", "-0.400"]]):
        compare(check, "T6", pair, ["HHI increase", "first-order CS", "exact CS"], target, row[:3])
    a, b = results
    check("T6.text", "Larger loss for 3+4 (%)", "13.5", change(a[2], b[2]))
    test("T6", "Ranking reversal and market contributions",
         a[0] > b[0] and 0 > a[1] > b[1] and 0 > a[2] > b[2]
         and a[3] < b[3] < 0 < b[4] < a[4] and a[4]-b[4] > b[3]-a[3],
         "A, B contributions by pair: " + " and ".join(
             f"({float(x[3]):.9f}, {float(x[4]):.9f})" for x in results))


def costs(check, test, out):
    g = network(3, 2, {(1, 2): ".1", (1, 3): "-.2", (2, 3): "-.2"})
    theta, c = vec(5, 5, "13.9"), vec(1, 1, 1)
    for label, new, target, direction in [
            ("Unchanged", c, ["0.305", "-0.122", "0.096"], 1),
            ("Reduced", vec(".2", ".2", 1), ["-0.140", "0.056", "-0.027"], -1)]:
        e = merger(g, theta, c, new_cost=new)
        validate("T8", label, e, g, (1, 2), test)
        compare(check, "T8", label, ["dp1=dp2", "dp3", "CS"], target, [e.dp[0], e.dp[2], e.cs])
        a, b = sum(e.parts[:2]), e.parts[2]
        test("T8", label+" | price and welfare signs",
             e.dp[0] == e.dp[1] and direction*e.dp[0] > 0 > direction*e.dp[2]
             and direction*b > -direction*a > 0,
             f"Market contributions A={float(a):.10f}, B={float(b):.10f}.")


def information(check, test, out):
    """Enumerate candidates, then derive the two thresholds from line crossings."""
    low, mid, high = R(1, 20), R(1, 10), R(3, 20)
    choices = (low, mid, high)
    sizes = (half, R(9, 2))
    shares = vec(".75", ".25")
    c = sp.ones(4, 1)  # one supporting cost vector, not an observed primitive
    values = {size: {} for size in sizes}
    lines, thresholds, details = {}, [], []
    for x, y in product(choices, repeat=2):
        g = network(4, 2, {(1, 2): ".1", (3, 4): ".1", (1, 3): -x,
                           (2, 3): -x, (1, 4): -y, (2, 4): -y})
        effects = []
        for size in sizes:
            q0 = sp.ones(2, 1).col_join(size*shares)
            theta = q0 + (sp.eye(4)/2-g)*(2*q0+c)
            e = merger(g, theta, c)
            label = f"Q={float(size)}, links {float(x)}, {float(y)}"
            validate("T7", label, e, g, (1, 2), test)
            test("T7", label+" | supporting inputs", e.pre.q == q0,
                 "Unit costs and calibrated positive intercepts.")
            values[size][x, y] = e.cs
            effects.append(e)
            details.append([size, x, y, e.cs, min(theta), min(e.pre.p), min(e.pre.q),
                            min(e.post.p), min(e.post.q)])
        a, b = effects
        slope = (b.cs-a.cs)/(sizes[1]-sizes[0])
        lines[x, y] = (a.cs-sizes[0]*slope, slope)
        u3, u4 = (x+mid*y)/(1-mid**2), (y+mid*x)/(1-mid**2)
        d = 2*mid/(1-2*mid-2*(x*u3+y*u4))
        test("T7", f"Affine form at {x}, {y}", a.dp == b.dp == sp.Matrix([d,d,-2*u3*d,-2*u4*d])
             and slope == 2*d*(shares[0]*u3 + shares[1]*u4)
             and lines[x, y][0] == -(2-2*mid)*d - (half-mid+u3**2+u4**2)*d**2,
             "Direct equilibria agree with the coefficients in the appendix.")
        thresholds += [-a.dp[k+2]/(2*shares[k]) for k in range(2)]
    with (out / "table7_networks.csv").open("w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)
        writer.writerow(["Q", "beta3", "beta4", "CS", "min_theta", "min_pre_p",
                         "min_pre_q", "min_post_p", "min_post_q"])
        writer.writerows([[float(z) for z in row] for row in details])
    base, slope = lines[mid, mid]
    roots = [(base-p)/(m-slope) for (x, y), (p, m) in lines.items() if (x == mid) != (y == mid)]
    qlo, qhi = min(roots), max(roots)
    check("T7.text", "Lower cutoff", "0.582", qlo)
    check("T7.text", "Upper cutoff", "1.893", qhi)
    test("T7", "Market size regions", len(roots) == 4 and max(thresholds) < sizes[0] < qlo < qhi < sizes[1],
         f"All nine require Q > {max(thresholds)} for positive post quantities. Crossings "
         + ", ".join(f"{float(t):.10f}" for t in sorted(roots))+".")
    targets = [
        [["-0.492", "-0.469", "0.023"], ["-0.486", "-0.475", "0.011"]],
        [["-0.273", "-0.212", "0.061"], ["-0.326", "-0.156", "0.170"]]]
    for j, size in enumerate(sizes):
        data = values[size]
        intervals = []
        for k in (0, 1):
            choices_cs = [value for key, value in data.items() if key[k] == mid]
            lo, hi = min(choices_cs), max(choices_cs)
            compare(check, "T7", f"Q={float(size)}, beta{k+3}", ["lower", "upper", "width"],
                    targets[j][k], [lo, hi, hi-lo])
            intervals.append((lo, hi))
        (l1, h1), (l2, h2) = intervals[::(1 if j == 0 else -1)]
        reduction = 1 - (h2-l2)/(h1-l1)
        test("T7", f"Q={float(size)} | strict ordering and width reduction",
             l1 < l2 < data[mid, mid] < h2 < h1,
             f"Relative reduction {float(100*reduction):.8f}%. Narrower when beta{4-j} is observed.")


# Table 5 · Estimation and infima
# Search over all eight links and check strict feasible examples. Derive lower endpoints separately.

# Inputs from ex:quantity-profiles-welfare-bounds. B products are ordered 3,4,5,6.
GA = sp.Matrix([[0, 10], [10, 0]]) / 100
U = sp.Matrix([[0, 5], [5, 0]]) / 100
W = sp.Matrix([[8, 2], [2, 8]]) / 100
GB = (U.row_join(W)).col_join(W.row_join(U))
Y = {
    "Equal profiles": sp.Matrix([[5, 5], [5, 5]]) / 4,
    "Unequal firm sizes": sp.Matrix([[9, 9], [1, 1]]) / 4,
    "Product specialization": sp.Matrix([[9, 1], [1, 9]]) / 4,
}
A = sp.eye(2) - 2 * GA
D = sp.eye(4) - 2 * GB
B = sp.eye(4) - GB - sp.diag(U, U)
h = GA * (2 * sp.ones(2, 1))  # pre-merger A quantities are both one
C, E = B.inv(), D.inv()


def lower_certificate(q):
    """Exact endpoint comparison. Symbols follow Bounds.md."""
    R = 4*E - C
    J = (3*C - C*D*C)/4
    r, c, j = R[0, 0], C[0, 0], J[0, 0]
    z2 = (1+c/r)/(10*r)
    # All matrix comparisons below are entrywise and use rational arithmetic.
    ok = (min(R) >= 0 and max(R) == r and min(C) >= 0 and min(r, c, j) > 0
          and min(c*R - r*C) >= 0 and min(j*R - r*J) >= 0
          and all(R[i, i] == r and C[i, i] == c and J[i, i] == j
                  for i in range(4))
          and c**2*z2 < sp.Rational(21, 100)**2)
    lower = min(-sp.Rational(19, 40),
                -19*(5*r*z2)/20 + min(C*q)*sp.sqrt(z2) - j*z2)
    return bool(ok), lower


def floating(x):
    return np.array(x, dtype=float)


a, b, d, e = map(floating, (A, B, D, E))
rhs = np.r_[floating(h).ravel(), np.zeros(4)]


def radial(z):
    """Return X, its unscaled direction K, the Schur norm and its derivative."""
    K = z[1:].reshape(2, 4)
    vals, vecs = eigh(4*K @ e @ K.T, a, check_finite=False)
    norm = np.sqrt(vals[-1])
    p = vecs[:, -1]  # p' A p = 1
    grad = (4/norm) * np.outer(p, p @ K @ e)
    return z[0]*K/norm, K, norm, grad


def criterion(z, q, sign):
    """Signed surplus and analytic gradient for SLSQP."""
    X, K, n, dn = radial(z)
    P = np.block([[a, -X], [-X.T, b]])
    y = np.linalg.solve(P, rhs)
    u, v = y[:2], y[2:]
    penalty = (3*b-d) @ v / 4
    cs = -.95*u.sum() + (q-penalty) @ v
    # Adjoint differentiation of the post-merger price equations.
    r = np.linalg.solve(P, np.r_[-.95, -.95, q-2*penalty])
    G = np.outer(r[:2], v) + np.outer(u, r[2:])
    dz = np.r_[np.sum(G*K), (z[0]*G - np.sum(G*X)*dn).ravel()] / n
    return sign*cs, sign*dz


def search(q, sign):
    """Enumerate column supports as starting points, then vary all eight links."""
    rng = np.random.default_rng(20261222)
    starts = [np.tile([(i >> j) & 1 for j in range(4)], 2) for i in range(1, 16)]
    starts += [rng.random(8) for _ in range(8)]
    simplex = dict(type="eq", fun=lambda z: z[1:].sum()-1,
                   jac=lambda z: np.r_[0., np.ones(8)])
    best, X, converged = np.inf, None, 0
    for k in starts:
        res = minimize(criterion, np.r_[.99, k/k.sum()], args=(q, sign),
                       method="SLSQP", jac=True, bounds=[(0, 1)]*9,
                       constraints=simplex, options={"ftol": 1e-13, "maxiter": 300})
        if not res.success or abs(simplex["fun"](res.x)) > 1e-8:
            continue
        converged += 1
        if res.fun < best:
            best, X = res.fun, radial(res.x)[0]
    if not converged:
        raise RuntimeError("Table 5 search failed at every start")
    return sign*best, X, converged


def direct(q, X):
    """Recover pre/post equilibria directly from demand and firm FOCs."""
    quantity = np.r_[1., 1., q]
    G = np.block([[floating(GA), -X], [-X.T, floating(GB)]])
    T = np.eye(6)/2 - G
    pre_firm = np.array([1, 2, 3, 3, 4, 4])
    post_firm = np.array([1, 1, 3, 3, 4, 4])
    pre, post = [T * (f[:, None] == f) for f in (pre_firm, post_firm)]
    mu0 = np.linalg.solve(pre, quantity)
    cost = np.full(6, 1 + mu0.max())
    p0 = cost + mu0
    intercept = quantity + T @ p0
    p1 = np.linalg.solve(T+post, intercept + post @ cost)
    q1 = intercept - T @ p1
    cs = -(quantity + q1) @ (p1-p0) / 2
    feasible = (min(X.flat) >= -1e-12 and min(intercept) > 0 and min(cost) > 0
                and min(p0) > 0 and min(p1) > 0 and min(q1) > 0
                and max(abs(q1 - post @ (p1-cost))) < 1e-11)
    return cs, feasible, np.linalg.eigvalsh(2*T)[0]


def strict_witness(q, X):
    """Perturb the closure candidate inward. Certify the rounded matrix exactly."""
    digits = 10**9
    Z = sp.Matrix(2, 4, [round((.999999*x + .00000001)*digits) for x in X.flat])/digits
    schur = A - 4*Z*E*Z.T
    strict = min(Z) > 0 and schur[0, 0] > 0 and schur.det() > 0
    G = GA.row_join(-Z).col_join((-Z.T).row_join(GB))
    R = sp.eye(6) - 2*G
    V = G + sp.diag(GA, U, U)
    p = (sp.eye(6)-V).inv() * h.col_join(sp.zeros(4, 1))
    quantity = sp.ones(2, 1).col_join(q)
    post = quantity - R*p/2
    cs = -(quantity+post).dot(p)/2
    return Z, cs, bool(strict and min(post) > 0)


def majorizes(source, target):
    """Every doubly stochastic two-by-two matrix mixes a row swap and identity."""
    swapped = source[::-1, :]
    diff = source - swapped
    if diff.is_zero_matrix:
        return source == target
    j = next(i for i, x in enumerate(diff) if x != 0)
    weight = (target[j]-swapped[j])/diff[j]
    return bool(0 <= weight <= 1 and swapped+weight*diff == target)


def run_bounds(check, test, out):
    case = "T5"
    eq, size, spec = Y.values()
    test(case, "Strict majorization of equal profiles",
         all(majorizes(y, eq) and not majorizes(eq, y) for y in (size, spec)))
    test(case, "Incomparable concentrated profiles",
         not majorizes(size, spec) and not majorizes(spec, size))
    test(case, "Specialization preserves both firm shares and HHI",
         eq * sp.ones(2, 1) == spec * sp.ones(2, 1))
    K = sp.diag(A, sp.eye(2)-2*U, sp.eye(2)-2*U)
    footnote2 = h.dot(A.inv()*h)/4
    test(case, "Portfolio symmetry and uniform admissibility",
         bool(K.is_positive_definite and D.is_positive_definite and
              all(min(y)**2 > footnote2 for y in Y.values())),
         "Minimum pre-merger quantity >= 1/4. Sufficient threshold = sqrt(1/40).")

    # Outside the search and certificates, store the printed comparison values.
    printed = {
        "Equal profiles": ("-0.475", "-0.098", "0.377"),
        "Unequal firm sizes": ("-0.535", "0.051", "0.586"),
        "Product specialization": ("-0.506", "0.027", "0.533"),
    }
    widths, rows = {}, []
    for name, y in Y.items():
        q = y.reshape(4, 1)
        candidates = []
        witness_cs = []
        for endpoint, sign in (("Lower", 1), ("Upper", -1)):
            label = name + " / " + endpoint
            value, X, count = search(floating(q).ravel(), sign)
            cs, ok, eig = direct(floating(q).ravel(), X)
            test(case, label + " closure and FOCs",
                 bool(ok and eig >= -1e-10 and abs(cs-value) < 1e-10),
                 f"{count}/23 starts converged. min eigenvalue = {eig:.3g}. "
                 f"Direct CS difference = {abs(cs-value):.2g}.")
            candidates.append(value)
            Z, strict_cs, strict_ok = strict_witness(q, X)
            witness_cs.append(strict_cs)
            test(case, label + " strict witness", strict_ok,
                 f"Exact rational Schur test. CS = {float(strict_cs):.10f}.")
            rows.append([name, endpoint, "Closure search", value, *X.flat])
            rows.append([name, endpoint, "Strict witness", float(strict_cs),
                         *[f"{float(x):.9f}" for x in Z]])
        lo, hi = candidates
        valid, exact_lo = lower_certificate(q)
        test(case, name + " lower certificate",
             bool(valid and abs(lo-float(exact_lo)) < 1e-10),
             f"Analytic infimum = {float(exact_lo):.12f}.")
        if y != eq:
            test(case, name + " admits both signs",
                 bool(witness_cs[0] < 0 < witness_cs[1]), "Two strict witnesses.")
        widths[name] = hi-lo
        for item, ref, value in zip(("Lower bound", "Upper bound", "Width"),
                                    printed[name], (lo, hi, hi-lo)):
            check(case, name + " / " + item, ref, value, "Established",
                  "Numerical estimate. Separate certificates check displayed rounding.")
    change = 100*(widths["Product specialization"]/widths["Equal profiles"]-1)
    check("T5.text", "Specialization / increase in width (%)", "41", change,
          "Established", "Calculated before rounding the endpoints.")
    with (out / "table5_matrices.csv").open("w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)
        writer.writerow(["profile", "endpoint", "type", "delta_cs",
                         *[f"x{i}{j}" for i in [1, 2] for j in [3, 4, 5, 6]]])
        writer.writerows(rows)


# Table 5 · Global bounds
# Use exact fractions and radicals to enclose the suprema, interval widths and percentage change.

def upper_enclosure(q, weight, shift):
    """Bound the supremum below by a closure point and above by a quadratic."""
    d = sp.Matrix([int(value == max(q)) for value in q])
    # The two rows of X are identical. Its scale makes the Schur constraint bind.
    X = sp.ones(2, 1)*d.T * sp.sqrt(R(1, 10)/d.dot(E*d))
    schur = A - 4*X*E*X.T
    u = (A-X*C*X.T).inv()*h
    v = C*X.T*u
    penalty = (3*B-D)/4
    witness = -R(19, 20)*sum(u) + q.dot(v) - v.dot(penalty*v)
    y = sp.Matrix([shift if value == R(1, 4) else 0 for value in q])
    t = weight
    quadratic = penalty + R(19, 4)*(t*(4*B*E*B-B) + (1-t)*(B-D/4))
    linear = q + R(19, 8)*(1-t)*D*y
    constant = -R(19, 20)*(1-t)*(R(1, 2) - R(5, 4)*y.dot(D*y))
    bound = sp.cancel(constant + linear.dot(quadratic.inv()*linear)/4)
    ok = (min(X) >= 0 and schur.det() == 0 and schur.trace() > 0
          and (A-X*C*X.T).is_positive_definite
          and min(A.inv()) >= 0 and min(y) >= 0 and 0 <= t <= 1
          and quadratic.is_positive_definite and witness <= bound)
    return bool(ok), witness, bound


def certified(lo, hi, target):
    radius = R(1, 2*10**len(target.partition(".")[2]))
    return bool(R(target)-radius < lo and lo <= hi and hi < R(target)+radius)


def outward(x, lower, digits=10):
    """Round outwards and confirm the direction against the exact expression."""
    scale = 10**digits
    n = int(sp.floor(scale*x) if lower else sp.ceiling(scale*x))
    if not (R(n, scale) <= x if lower else R(n, scale) >= x):
        raise ArithmeticError("Outward rounding failed")
    return ("-" if n < 0 else "") + str(abs(n)//scale) + "." + str(abs(n)%scale).zfill(digits)


def run_certificates(check, test, out):
    # Rational choices of dual parameters. Their optimality is immaterial.
    params = [(2369, 0), (3738, 160), (3548, 88)]
    references = [("-0.475", "-0.098", "0.377"), ("-0.535", "0.051", "0.586"),
                  ("-0.506", "0.027", "0.533")]
    widths, rows = [], []

    def record(name, statistic, pair, target, valid):
        lo, hi = pair
        a, b = outward(lo, True), outward(hi, False)
        ok = valid and certified(lo, hi, target)
        test("T5", name+" | certified "+statistic, ok,
             f"Outward enclosure [{a}, {b}]. Reported {target}.")
        rows.append([name, statistic, target, a, b, ok])

    for (name, profile), (t, shift), targets in zip(Y.items(), params, references):
        q = profile.reshape(4, 1)
        low_ok, infimum = lower_certificate(q)
        up_ok, left, right = upper_enclosure(q, R(t, 10000), R(shift, 10000))
        width = (left-infimum, right-infimum)
        valid = low_ok and up_ok and width[0] > 0
        record(name, "infimum", (infimum, infimum), targets[0], low_ok)
        record(name, "supremum", (left, right), targets[1], up_ok)
        record(name, "width", width, targets[2], valid)
        widths.append((valid, *width))
    a, b = widths[0], widths[2]
    increase = (100*(b[1]/a[2]-1), 100*(b[2]/a[1]-1))
    record("Specialization versus equal profiles", "increase (%)", increase, "41", a[0] and b[0])

    # A second, short proof of the sign for the equal-quantity profile.
    one = sp.ones(4, 1)
    m = 7*B-4*D
    test("T5", "Equal profiles | uniform consumer harm",
         bool(m.is_positive_definite and (3*B-D).is_positive_definite
              and m*one == R(14, 5)*one and R(19, 20)**2 > R(25, 28)
              and Y["Equal profiles"] == R(5, 4)*sp.ones(2, 2)),
         "Analytic sign check independent of both optimization and endpoint precision.")
    with (out / "table5_certificates.csv").open("w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)
        writer.writerow(["profile", "statistic", "printed", "enclosure_lo", "enclosure_hi", "certified"])
        writer.writerows(rows)


# Comparison and reporting
# The script compares computed results with the printed digits and records all failed checks.

TABLES = {
    "T1": "Balanced network",
    "T2": "System-component network",
    "T3": "Aggregate markups",
    "T4": "Quantity alignment",
    "T5": "Consumer-surplus bounds",
    "T6": "Concentration rankings",
    "T7": "Value of demand information",
    "T8": "Cost reductions",
    "Other": "Network illustrations",
}
COUNTS = {"T3": 6, "T4": 9, "T5": 9, "T6": 6, "T7": 12, "T8": 6}
LABELS = dict(zip(TABLES, [
    "tab:balanced-complement-signs", "tab:system-component-substitute-signs",
    "tab:joint-sorting-markups", "tab:cs-quantity-alignment",
    "tab:quantity-profiles-welfare-bounds", "tab:hhi-complementary-market-size",
    "tab:value-demand-links", "tab:cost-reduction-cs", "See README.md"]))


def save(path, headings, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(headings)
        writer.writerows(rows)


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    numbers, conditions = [], []

    def check(case, item, printed, result, support="Established", note=""):
        # Exact printed precision. The specified T3 inputs are exact equalities.
        target = sp.Rational(printed)
        computed = sp.Rational(str(result)) if isinstance(result, (float, np.floating)) else result
        difference = computed-target
        unit = sp.Rational(1, 10**len(printed.partition(".")[2]))
        same = (difference == 0 if case == "T3.text" else 2*abs(difference) < unit)
        code = case.split(".")[0]
        numbers.append([case, item, printed, f"{float(computed):.12f}",
                        f"{float(difference):+.12g}", "Match" if same else "Mismatch",
                        support if same else "Review", LABELS[code], note])

    def test(case, item, passed, note=""):
        conditions.append([case, item, "PASS" if passed else "REVIEW", note])

    for section, module in [
            ("Other", run_schematics), ("T1", run_signs), ("T3", sorting),
            ("T5", run_bounds), ("T5", run_certificates), ("T6", rankings),
            ("T7", information), ("T8", costs)]:
        try:
            module(check, test, out)
        except Exception as exc:
            traceback.print_exc()
            test(section, module.__module__+"."+module.__name__, False, repr(exc))

    # Keep coverage separate from numerical agreement.
    for table, count in {**COUNTS, "T3.text": 20, "T5.text": 1,
                         "T6.text": 1, "T7.text": 2}.items():
        names = [r[1] for r in numbers if r[0] == table]
        if len(set(names)) != count or len(names) != count:
            test(table.split(".")[0], "Coverage of "+table, False, f"Expected {count} values.")
    for table in ("T1", "T2"):
        if sum(r[0] == table and r[1].startswith("Insider signs") for r in conditions) != 3:
            test(table, "Sign coverage", False, "Expected three pairs of insider signs.")
    bad = {r[0] for r in conditions if r[2] != "PASS"}
    for row in numbers:
        if row[0].split(".")[0] in bad:
            row[6] = "Review"
    save(out/"comparison.csv", ["case", "item", "reported", "computed", "computed_minus_reported",
                                "reproduction", "conclusion", "TeX_label", "note"], numbers)
    save(out/"checks.csv", ["case", "check", "status", "evidence"], conditions)

    lines = ["A Network Approach to Merger Analysis", "Numerical replication", "",
             f"Python {platform.python_version()}    NumPy {np.__version__}    "
             f"SciPy {scipy.__version__}    SymPy {sp.__version__}", ""]
    for code, name in TABLES.items():
        numeric = [r for r in numbers if r[0].split(".")[0] == code]
        logical = [r for r in conditions if r[0] == code]
        passed = sum(r[5] == "Match" for r in numeric)+sum(r[2] == "PASS" for r in logical)
        total = len(numeric)+len(logical)
        lines.append(f"{code:5} {name:32} {passed:3}/{total:<3}  "
                     + ("PASS" if passed == total and total else "REVIEW"))
    failures = [r for r in numbers if r[5] != "Match"] + [r for r in conditions if r[2] != "PASS"]
    cells = sum(r[0] in COUNTS and r[5] == "Match" for r in numbers)
    extra = sum(r[0].endswith(".text") and r[5] == "Match" for r in numbers)
    lines += ["", f"Numerical cells in Tables 3-8 matched    {cells}/48",
              f"Additional numerical comparisons matched {extra}/24",
              f"Other checks passed                      {sum(r[2]=='PASS' for r in conditions)}/{len(conditions)}"]
    if failures:
        lines += ["", "Review the following items"] + [" | ".join(r) for r in failures]
    else:
        lines += ["", "All checks passed. Table 5 is certified at the precision printed in the paper.",
                  "See comparison.csv for values and checks.csv for evidence."]
    text = "\n".join(lines)+"\n"
    (out/"summary.txt").write_text(text, encoding="utf-8")
    print(text, end="")
    return int(bool(failures))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"), help="Output directory")
    sys.exit(main(parser.parse_args().out))
