# A Network Approach to Merger Analysis

**Kota Murayama** · Replication code v1.0.1 · 22 December 2026

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/kotamurayama/network-merger/blob/v1.0.1/Network_Merger.ipynb)
[![Replication](https://github.com/kotamurayama/network-merger/actions/workflows/replication.yml/badge.svg?branch=main)](https://github.com/kotamurayama/network-merger/actions/workflows/replication.yml)

[Working paper](https://drive.google.com/file/d/1Lq4FFXVoD_8BBv59DejQGwjNlzsZkhyz/view) · [arXiv](https://arxiv.org/abs/2612.16141) · [Download v1.0.1](https://github.com/kotamurayama/network-merger/archive/refs/tags/v1.0.1.zip) · [Results](reference/summary.txt)

This package reproduces the numerical examples in the [22 December 2026 working paper](https://kotamurayama.github.io/#mergers). The computations use the TeX snapshot identified below. The table numbers, numerical entries and signs match those in the earlier PDF on the author’s website.

All 48 numerical results in Tables 3–8 match the paper at the precision shown. All 12 insider signs in Tables 1–2 follow from the first-order conditions for feasible equilibria. The bounds in Table 5 also admit independent mathematical certificates.

## Start here

- **Run in your browser.** Select [Open in Colab](https://colab.research.google.com/github/kotamurayama/network-merger/blob/v1.0.1/Network_Merger.ipynb), then **Runtime → Run all**. The notebook includes the inputs, code and mathematical notes.
- **Read the results.** View the [numerical comparisons](reference/comparison.csv) and [Table 5 bounds](reference/table5_certificates.csv) on GitHub. For the offline report, extract the ZIP and open `Report.html` in a browser.
- **Use a notebook.** Open [Network_Merger.ipynb](Network_Merger.ipynb) in a Python notebook environment with the three libraries listed below. Select **Run All**. The notebook is self-contained and writes to a fresh directory.
- **Run the script.** In a Python 3.10+ environment, open a terminal in the extracted folder and run the following commands. Only the second command is needed if the libraries are already installed.

```sh
python -m pip install -r requirements.txt
python verify.py
```

The single script includes all inputs. It needs no manuscript, author data, API key or network access. It writes to `results/` and exits with status 1 if a check fails. To choose a fresh destination, run `python verify.py --out my_results`. The saved reference outputs stay in `reference/`.

A typical run takes a few seconds on a CPU. For the same package versions as the automated checks, use `python -m pip install -r requirements-reference.txt` on Python 3.12.

The reference run used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and SymPy 1.14.0. Other versions may yield different final digits or equivalent optimizer locations. The mathematical certificates use exact arithmetic.

## Check the notebook

After running `python verify.py`, run both commands in the same environment.

```sh
python check_notebook.py
python -m unittest -v test_check_notebook
```

The checker executes all notebook code cells in a fresh directory. It requires all six output files to match the script byte for byte, including computed values, certificate endpoints, search matrices and the Table 7 grid. A missing file or difference stops the check.

It also compares the run with `reference/`. The printed targets, exact-arithmetic results, certificate endpoints, Table 7 grid and test outcomes must agree. Library versions and Table 5 search diagnostics can vary. The checker validates the saved matrices in both runs, recomputes their surplus changes and checks the estimates against the unrounded endpoints. Across environments it allows absolute differences up to `1e-8` for Table 5 search values and `1e-5` percentage points for the increase in width. The exact enclosures determine the published rounding.

## Where to look

| File | Contents |
|---|---|
| [summary.txt](reference/summary.txt) | Counts and library versions |
| [comparison.csv](reference/comparison.csv) | All printed numerical results, extra comparisons, differences, TeX labels and status |
| [checks.csv](reference/checks.csv) | Sign regions, feasibility, equilibrium checks and interpretation |
| [table5_matrices.csv](reference/table5_matrices.csv) | Matrices from the search and strictly admissible witnesses |
| [table5_certificates.csv](reference/table5_certificates.csv) | Outward enclosures for bounds, widths and the percentage change |
| [table7_networks.csv](reference/table7_networks.csv) | All nine candidate networks at each market size |
| [Signs.md](Signs.md) | Derivation of both sign tables and feasibility conditions |
| [Bounds.md](Bounds.md) | Table 5 model, search, admissibility and exact infima |
| [Certificates.md](Certificates.md) | Table 5 sign proof and certified rounding of the suprema and widths |

## Scope and source map

The equilibrium checks use the paper’s restriction to price profiles with strictly positive demand for every product. Deviations that drive sales of any product to zero are outside this game.

The inputs and published targets were transcribed from the active TeX source. Calculations start from the economic model. Reported predictions enter the comparisons only. The script is tied to this manuscript version and does not parse later drafts.

| Source | Location in network_merger.tex | Code entry point |
|---|---|---|
| Examples 1–2 | Lines 301–406, balanced and system-component graphs | `run_schematics` |
| Examples 3–4, Tables 1–2 | Lines 752–858, insider signs | `run_signs` |
| Example 5, Table 3 | Lines 980–1059, joint sorting | `sorting` |
| Example 6, Table 4 | Lines 1117–1147, quantity alignment | `sorting` |
| Example 7, Table 5 | Lines 1157–1303, unknown cross-market links | `run_bounds`, `run_certificates` |
| Example 8, Table 6 | Lines 1433–1552, concentration rankings | `rankings` |
| Example 9, Table 7 | Lines 1555–1623 and 2346–2375, information | `information` |
| Example 10, Table 8 | Lines 1728–1780, cost reductions | `costs` |

Figures 1–5 and 7 encode signs, ownership or ordinal link strengths. Figure 6 supplies numerical weights. Figure 8 shows link classes and quantity ranks. The code checks economic content, including the ownership update in Section 6.1. The 14 percent price estimate cited in the introduction comes from a separate empirical study. The manuscript contains no data to re-estimate it. Separate online appendices and general theorem proofs are outside this numerical replication.

The 24 additional comparisons comprise 20 initial markups and quantities across the two networks in Example 5, two percentage changes in Examples 7 and 8, and two thresholds in Example 9. Repeated statements of a table result are counted once. A test can check several linked conditions, including both signs in a single ratio region. The 167 other checks count tests. Some tests cover multiple claims.

## Method

Use $T=I/2-G$ and let $W$ retain only the within-owner entries of $T$, including the diagonal. In the model, $q=\theta-Tp$ and the portfolio profit derivatives are $q-W(p-c)$. Hence the price solution is

$$
(T+W)p=\theta+Wc .
$$

The script checks positive definiteness, all original first-order conditions and strict positivity. Each own-price Hessian is $-2T_{ff}$, negative definite by the model restriction, and the feasible region is convex. Thus an interior solution is optimal for each owner. Positive definiteness of $T+W$ ensures uniqueness. For the fully specified cases the code computes the utility gain net of expenditure directly and checks it against

$$
\Delta CS=-\tfrac12 (q^{\mathrm{pre}}+q^{\mathrm{post}})^\top(p^{\mathrm{post}}-p^{\mathrm{pre}}).
$$

In Tables 3, 4, 6, 7 and 8 the inputs are exact fractions. All changes and percentages use unrounded values. The comparison uses a strict half-unit at the last printed place. The initial conditions in Table 3 require exact equality. Table 5 uses both a floating-point search and rigorous enclosures. Extra search digits serve as diagnostics.

- **Table 4.** The demand intercepts vary affinely in the quantity gap. The coefficient matrices are constant, so prices and quantities are affine too. Endpoint positivity covers the entire interval. The price change is constant within each network because the insiders' initial markups are constant. The surplus gap is therefore affine and crosses zero once, at approximately 0.108151.
- **Table 6.** The first-order column is the derivative in the direction of additional internalization, evaluated at the original network. The code also calculates the paper's quantity-weighted HHI expression and compares the two. Losses rise by 13.45555% for the second merger.
- **Table 7.** With initial quantities fixed, unit costs give one admissible set of intercepts. The solver checks both equilibria at both market sizes. The common price changes across sizes and fixed shares imply affine surplus lines. Four intersections with the baseline give the cutoffs. The two width reductions are 52.08% and 64.21%.
- **Table 8.** Price changes include the change in costs. In the cost-reduction case the loss on the complement exceeds the gains on both insiders combined.

**Source fingerprint**  
`network_merger.tex` · 145,975 bytes · SHA-256  
`9f74abb00c688ff52f2fb03d5a04bdeffdcc0de4cf9ff57891049a4f37729897`
