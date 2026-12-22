"""Run the repository's notebook in a fresh temporary folder after verify.py."""
import csv
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as fp:
        return list(csv.DictReader(fp))


def main():
    notebook = json.loads((ROOT / "Network_Merger.ipynb").read_text(encoding="utf-8"))
    cells = [cell for cell in notebook["cells"] if cell["cell_type"] == "code"]
    if not cells or not (ROOT / "results" / "comparison.csv").is_file():
        raise RuntimeError("Run verify.py first in the repository root.")
    scope = {"__name__": "__main__"}
    with TemporaryDirectory() as tmp:
        cwd = Path.cwd()
        try:
            os.chdir(tmp)
            for cell in cells:
                code = compile("".join(cell["source"]), cell["id"], "exec")
                exec(code, scope)
            output = scope["output_dir"]
            for file, keys in [
                ("comparison.csv", ("case", "item", "reported", "reproduction", "conclusion")),
                ("checks.csv", ("case", "check", "status")),
                ("table5_certificates.csv", ("profile", "statistic", "printed", "certified")),
            ]:
                def outcomes(folder):
                    return [tuple(row[k] for k in keys) for row in read_csv(folder/file)]

                actual = outcomes(ROOT/"results")
                if not actual or actual != outcomes(output) or actual != outcomes(ROOT/"reference"):
                    raise ValueError(f"Different results in {file}")
        finally:
            os.chdir(cwd)
    print(f"Notebook and script agree with the reference outcomes ({len(cells)} code cells).")


if __name__ == "__main__":
    main()
