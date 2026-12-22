"""Run after verify.py. Compare every fresh output and check the published results."""
import csv
from decimal import Decimal
import json
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from verify import Y, direct, floating, strict_witness

ROOT = Path(__file__).resolve().parent
TABLES = {
    "comparison.csv": 72,
    "checks.csv": 167,
    "table5_certificates.csv": 10,
    "table5_matrices.csv": 12,
    "table7_networks.csv": 18,
}
OUTPUTS = (*TABLES, "summary.txt")
LINKS = [f"x{i}{j}" for i in (1, 2) for j in (3, 4, 5, 6)]


def compare_runs(script, notebook):
    """No tolerances within one environment, including diagnostic columns."""
    for name in OUTPUTS:
        if (script / name).read_bytes() != (notebook / name).read_bytes():
            raise ValueError(f"Different results in {name} between script and notebook")


def read_rows(folder, name):
    with (folder / name).open(encoding="utf-8", newline="") as fp:
        reader = csv.DictReader(fp, strict=True)
        rows = list(reader)
    fields = reader.fieldnames
    if (not fields or len(set(fields)) != len(fields) or len(rows) != TABLES[name]
            or any(None in r or None in r.values() for r in rows)):
        raise ValueError(f"Invalid header, row count or missing field in {folder / name}")
    return rows


def matrix_estimates(rows, path):
    """Check both saved runs. Equivalent optima need not have the same links."""
    estimates, widths = [], []
    pairs = iter(rows)
    for profile, quantities in Y.items():
        q = quantities.reshape(4, 1)
        endpoints = []
        for endpoint in ("Lower", "Upper"):
            search, witness = next(pairs), next(pairs)
            label = f"{path}, {profile} {endpoint}"
            for row, kind in ((search, "Closure search"), (witness, "Strict witness")):
                if (row["profile"], row["endpoint"], row["type"]) != (profile, endpoint, kind):
                    raise ValueError(f"Wrong matrix label in {label}")
            X = np.array([float(search[k]) for k in LINKS]).reshape(2, 4)
            if not np.isfinite(X).all() or X.min() < -1e-12 or X.max() > .5:
                raise ValueError(f"Invalid search links in {label}")
            value = float(search["delta_cs"])
            cs, feasible, eigenvalue = direct(floating(q).ravel(), X)
            if not (feasible and eigenvalue >= -1e-10 and abs(cs - value) < 1e-10):
                raise ValueError(f"Invalid closure search in {label}")
            Z, strict_cs, valid = strict_witness(q, X)
            exact_links = [f"{float(x):.9f}" for x in Z]
            if (not valid or [witness[k] for k in LINKS] != exact_links
                    or not math.isclose(float(strict_cs), float(witness["delta_cs"]),
                                        rel_tol=0, abs_tol=1e-12)):
                raise ValueError(f"Invalid strict witness in {label}")
            endpoints.append(value)
        lo, hi = endpoints
        if hi <= lo:
            raise ValueError(f"Invalid width for {profile} in {path}")
        widths.append(hi - lo)
        estimates.extend((lo, hi, hi - lo))
    estimates.append(100 * (widths[-1] / widths[0] - 1))
    return estimates


def check_estimates(folder, tables):
    # Reconstruct every T5 comparison from the unrounded saved search results.
    name = "table5_matrices.csv"
    values = matrix_estimates(tables[name], folder / name)
    rows = [r for r in tables["comparison.csv"] if r["case"] in ("T5", "T5.text")]
    for row, value in zip(rows, values, strict=True):
        difference = Decimal(str(value)) - Decimal(row["reported"])
        if (row["computed"] != f"{value:.12f}"
                or row["computed_minus_reported"] != f"{float(difference):+.12g}"):
            raise ValueError(f"Inconsistent Table 5 estimate in {folder}, {row['item']}")


def matches(name, key, a, b):
    """Allow cross-platform variation only for numerical search diagnostics."""
    if a[key] == b[key]:
        return True
    if name == "checks.csv" and key == "evidence" and a["case"] == "T5":
        return a["check"].endswith((" closure and FOCs", " strict witness"))
    if name == "table5_matrices.csv" and key in LINKS:
        return True  # The links in both runs have passed matrix_estimates.
    if ((name == "table5_matrices.csv" and key == "delta_cs")
            or (name == "comparison.csv" and a["case"] in ("T5", "T5.text")
                and key in ("computed", "computed_minus_reported"))):
        limit = 1e-5 if a.get("case") == "T5.text" else 1e-8
        return abs(float(a[key]) - float(b[key])) <= limit
    return False


def compare_reference(script, reference):
    def load(folder):
        tables = {n: read_rows(folder, n) for n in TABLES}
        check_estimates(folder, tables)
        return tables

    actual, saved = load(script), load(reference)
    for name in TABLES:
        for i, (a, b) in enumerate(zip(actual[name], saved[name], strict=True), 1):
            if list(a) != list(b):
                raise ValueError(f"Different headers in {name}")
            for key in a:
                if not matches(name, key, a, b):
                    raise ValueError(f"Different reference result in {name}, row {i}, {key}: "
                                     f"{a[key]!r} vs {b[key]!r}")

    def summary(folder):
        lines = (folder / "summary.txt").read_text(encoding="utf-8").splitlines()
        if len(lines) < 4 or not lines[3].startswith("Python "):
            raise ValueError(f"Invalid summary in {folder}")
        return lines[:3] + lines[4:]  # Library versions vary across environments.

    if summary(script) != summary(reference):
        raise ValueError("Different reference results in summary.txt")


def main():
    script = ROOT / "results"
    if not (script / "comparison.csv").is_file():
        raise RuntimeError("Run verify.py first in the repository root.")
    notebook = json.loads((ROOT / "Network_Merger.ipynb").read_text(encoding="utf-8"))
    cells = [cell for cell in notebook["cells"] if cell["cell_type"] == "code"]
    if not cells:
        raise ValueError("The notebook contains no code cells.")
    scope = {"__name__": "__main__"}
    with TemporaryDirectory() as tmp:
        cwd = Path.cwd()
        try:
            os.chdir(tmp)
            for cell in cells:
                code = compile("".join(cell["source"]), cell["id"], "exec")
                exec(code, scope)
            output = Path(scope["output_dir"]).resolve()
            if output.parent != Path(tmp).resolve():
                raise ValueError("Expected a fresh notebook output directory.")
            compare_runs(script, output)
        finally:
            os.chdir(cwd)
    compare_reference(script, ROOT / "reference")
    print(f"Script and notebook match byte for byte in all {len(OUTPUTS)} files "
          f"({len(cells)} code cells). Reference checks passed.")


if __name__ == "__main__":
    main()
