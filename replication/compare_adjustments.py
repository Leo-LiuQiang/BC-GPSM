#!/usr/bin/env python3
"""Re-tabulate released outcome-adjustment diagnostics; no fitting or downloads.

Uses only Python's standard library. The pinned public evidence manifest and the
two consumed CSV files must match their released SHA256 identities. The table
compares genuinely zero adjustment with fitted linear adjustment. Historical
outcome_model='none' is an intercept adjustment and is not the zero comparator.
"""
from collections import defaultdict
from pathlib import Path
import argparse
import csv
import hashlib
import io
import json
import math
import platform
import statistics

ROOT = Path(__file__).resolve().parent
INPUT_DIR = Path("Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/statistical")
CELLS = (
    ("r01_k3_n1500_normal", "3 / 1500 / normal"),
    ("r02_k4_n1500_normal", "4 / 1500 / normal"),
    ("r03_k5_n1500_normal", "5 / 1500 / normal"),
    ("r04_k5_n6000_normal", "5 / 6000 / normal"),
    ("r05_k5_n1500_bounded", "5 / 1500 / bounded"),
)
METHODS = ["matching_estimated_" + a + "_pooled" for a in ("zero", "intercept", "linear", "true")]
METHODS += ["aipw_estimated_linear", "outcome_regression_linear"]


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def group(rows, keys):
    result = defaultdict(list)
    for row in rows:
        result[tuple(row[k] for k in keys)].append(row)
    return result


def mcse(values):
    return statistics.stdev(values) / math.sqrt(len(values))


def csv_bytes(rows):
    s = io.StringIO(newline="")
    w = csv.DictWriter(s, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
    return s.getvalue().encode()


def table_bytes(rows):
    index = {(r["cell"], r["method"]): r for r in rows}
    lines = ["% Re-tabulation of verified 0.1.0.9001 diagnostic results; no new fits.",
             r"\begin{tabular}{llrrrrr}", r"\toprule",
             r"$K$ / $n$ / covariates & Adjustment & $|$Bias$|$ & RMSE & Width & Coverage & MCSE \\",
             r"\midrule"]
    fields = ("mean_absolute_contrast_bias", "mean_contrast_rmse", "mean_interval_width",
              "mean_coverage", "dataset_level_mcse")
    for cell, label in CELLS:
        for adjustment, display in (("zero", "Zero"), ("linear", "Linear")):
            row = index[(cell, "matching_estimated_" + adjustment + "_pooled")]
            values = " & ".join(f"{row[f]:.3f}" for f in fields)
            lines.append(f"{label if adjustment == 'zero' else ''} & {display} & {values} " + r"\\")
        lines.append(r"\addlinespace")
    lines.extend((r"\bottomrule", r"\end{tabular}"))
    return ("\n".join(lines) + "\n").encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence-root", type=Path, default=ROOT,
                        help="Prepared public tree containing PUBLIC_EVIDENCE_MANIFEST.csv; default: this directory.")
    parser.add_argument("--output", type=Path, default=Path("runs/adjustments"),
                        help="Output directory, relative to this script's directory unless absolute.")
    args = parser.parse_args()
    evidence = args.evidence_root.resolve(strict=True)
    output = (args.output if args.output.is_absolute() else ROOT / args.output).resolve()
    require(not output.is_relative_to(evidence / "Package_Manuscript"),
            "Output must not be inside the released source/evidence subtree.")

    pin = json.loads((ROOT / "asset.json").read_text())
    manifest_path = evidence / "PUBLIC_EVIDENCE_MANIFEST.csv"
    require(manifest_path.is_file(), "Public evidence is missing; first run prepare.py.")
    manifest_hash = sha(manifest_path)
    require(manifest_hash == pin["manifest_sha256"], "Public evidence manifest SHA256 mismatch.")
    with manifest_path.open(newline="") as f:
        manifest = list(csv.DictReader(f))
    index = {r["path"]: r for r in manifest}
    require(len(index) == len(manifest), "Duplicate public manifest paths.")

    inputs = []
    data = {}
    for name in ("replication_results.csv", "performance_by_contrast.csv"):
        relative = (INPUT_DIR / name).as_posix()
        require(relative in index, "Required evidence is not declared in the public manifest: " + relative)
        path = evidence / relative
        expected = index[relative]
        require(path.is_file() and path.stat().st_size == int(expected["bytes"])
                and sha(path) == expected["sha256"], "Input checksum mismatch: " + relative)
        inputs.append(dict(path=relative, sha256=expected["sha256"], bytes=int(expected["bytes"])))
        with path.open(newline="") as f:
            data[name] = list(csv.DictReader(f))

    rows = data["replication_results.csv"]
    perf = data["performance_by_contrast.csv"]
    require(len(rows) == 105300 and len(perf) == 702, "Unexpected full-study record counts.")
    require(len(group(rows, ("cell", "replication", "method", "contrast"))) == len(rows), "Duplicate result key.")
    require(all(r["status"] == "success" and r["warning"] == "" and r["error"] == "" for r in rows),
            "Unexpected failure/warning: this release's complete study must contain none.")
    perf_index = {(r["cell"], r["method"], r["contrast"]): r for r in perf}
    require(len(perf_index) == len(perf), "Duplicate summary key.")
    maximum_error = 0.0
    for key, z in group(rows, ("cell", "method", "contrast")).items():
        require(len(z) == 150 and key in perf_index, "Incomplete contrast replication set.")
        errors = [float(r["estimate"]) - float(r["truth"]) for r in z]
        metrics = dict(signed_bias=statistics.mean(errors),
                       empirical_sd=statistics.stdev(float(r["estimate"]) for r in z),
                       rmse=math.sqrt(statistics.mean(x*x for x in errors)))
        if key[1].startswith("matching_"):
            require(all(r["covered"] in ("TRUE", "FALSE") and
                        all(math.isfinite(float(r[f])) for f in ("conditional_multiplier_sd", "ci_lower", "ci_upper"))
                        for r in z), "Invalid matching interval record.")
            metrics.update(coverage=statistics.mean(r["covered"] == "TRUE" for r in z),
                           mean_conditional_multiplier_sd=statistics.mean(float(r["conditional_multiplier_sd"]) for r in z))
        for name, value in metrics.items():
            require(math.isfinite(value) and math.isfinite(float(perf_index[key][name])), "Nonfinite summary.")
            maximum_error = max(maximum_error, abs(value - float(perf_index[key][name])))
    require(maximum_error < 1e-12, "Replication records do not reproduce released performance summaries.")

    result = []
    for (cell, method), z in group(rows, ("cell", "method")).items():
        if method not in METHODS:
            continue
        p = [r for r in perf if r["cell"] == cell and r["method"] == method]
        datasets = group(z, ("replication",))
        require(len(datasets) == 150, "Expected 150 datasets per cell and method.")
        coverage = [statistics.mean(r["covered"] == "TRUE" for r in zz) for zz in datasets.values()] \
            if method.startswith("matching_") else []
        result.append(dict(cell=cell, method=method, attempted_datasets=len(datasets),
            mean_absolute_contrast_bias=statistics.mean(abs(float(r["signed_bias"])) for r in p),
            mean_contrast_rmse=statistics.mean(float(r["rmse"]) for r in p),
            mean_coverage=statistics.mean(coverage) if coverage else "",
            dataset_level_mcse=mcse(coverage) if coverage else "",
            mean_interval_width=statistics.mean(float(r["ci_upper"]) - float(r["ci_lower"]) for r in z) if coverage else ""))
    result.sort(key=lambda r: (r["cell"], r["method"]))
    require(len(result) == 30 and {r["cell"] for r in result} == {c for c, _ in CELLS}, "Unexpected comparison cells.")
    outputs = {"CURRENT_ADJUSTMENT_COMPARISON.csv": csv_bytes(result),
               "adjustment_vs_unadjusted_table.tex": table_bytes(result)}
    require(sha(manifest_path) == manifest_hash and all(sha(evidence / r["path"]) == r["sha256"] for r in inputs),
            "An evidence input changed during re-tabulation.")
    provenance = dict(scope="Read-only re-tabulation of released full diagnostic evidence; no fits or downloads.",
        producing_package="0.1.0.9001", producing_datasets=750, datasets_per_cell=150,
        script_sha256=sha(Path(__file__).resolve()), python=platform.python_version(),
        public_manifest_sha256=manifest_hash, verified_input_subset=inputs,
        max_summary_reaggregation_difference=maximum_error, inputs_unchanged=True,
        outputs={name:dict(sha256=hashlib.sha256(content).hexdigest(), bytes=len(content)) for name,content in outputs.items()},
        interpretation="The TeX table's Zero means zero adjustment, not the historical intercept alias. Bias and RMSE average separate contrast summaries. Coverage MCSE uses dataset-level average indicators. A zero empirical MCSE does not imply certainty. Experimental intervals lack a general sampling-validity guarantee. AIPW and outcome-regression rows in the CSV have no intervals.")
    outputs["ADJUSTMENT_RETABULATION_PROVENANCE.json"] = (json.dumps(provenance, indent=2) + "\n").encode()
    # Check every target before writing any output; conflicting files are retained.
    for name, content in outputs.items():
        target = output / name
        require(not target.is_symlink(), "Symlink output refused: " + str(target))
        require(not target.exists() or target.read_bytes() == content, "Existing output differs; use a new output directory: " + str(target))
    output.mkdir(parents=True, exist_ok=True)
    for name, content in outputs.items():
        target = output / name
        if not target.exists():
            target.write_bytes(content)
    print(f"Verified 750 released datasets; wrote 30 comparison rows and the 10-row supplementary table to {output}")


if __name__ == "__main__":
    main()
