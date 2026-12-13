#!/usr/bin/env python3
"""Collect the Snakemake benchmark files of a run into tables for the thesis.

Standalone (not wired into the Snakefile yet), run after the pipeline from the repository root:

    python workflow/scripts/summarize_benchmarks.py --results results --out results/benchmarks/summary \
        [--graph-stats results/visualizations/graph_stats.tsv] [--threads rule=n ...]

Reads every results/benchmarks/**/*.tsv (columns of Snakemake's benchmark directive: s, h:m:s, max_rss,
max_vms, max_uss, max_pss, io_in, io_out, mean_load, cpu_time; memory in MB) and writes

    benchmark_jobs.tsv        one row per job: step, wildcard (sample / taxid), method, all measured columns,
                              threads and CPU efficiency (cpu_time / (s * threads))
    benchmark_summary.tsv     one row per step: jobs, median / IQR / max wall time, total CPU hours,
                              median and max peak memory (max_rss), median CPU efficiency
    benchmark_per_sample.tsv  per sample the wall time of every per-sample step and their sum (the library
                              of its species is listed separately, it is shared by all samples of the species)
    benchmark_summary.tex     the summary as a booktabs table for the thesis
    benchmark_scaling.tsv     only with --graph-stats: Noisy-OR / graph wall time and memory next to the
                              graph size of the sample (peptides, proteins, edges, largest component)
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

# step name -> (file name pattern, threads as set in workflow/rules). Sample IDs can contain "_"
# (e.g. 667_17), so the method of the species-id steps is matched explicitly and the rest is the sample.
METHODS = r"(diaumpire|msfragger_dia|diatracer)"
STEPS = {
    "species_id/diaumpire": (r"^diaumpire_(?P<wc>.+)$", 8),
    "species_id/diatracer": (r"^diatracer_(?P<wc>.+)$", 8),
    "species_id/msfragger": (rf"^msfragger_{METHODS}_(?P<wc>.+)$", 8),
    "species_id/philosopher": (rf"^philosopher_{METHODS}_(?P<wc>.+)$", 4),
    "diann/library_generation": (r"^library_generation_(?P<wc>.+)$", 8),
    "diann/search": (r"^search_(?P<wc>.+)$", 8),
    "inference/build_graph": (r"^build_graph_(?P<wc>.+)$", 1),
    "inference/noisy_or": (r"^noisy_or_(?P<wc>.+)$", 1),
    "inference/final_report": (r"^final_report_(?P<wc>.+)$", 1),
    # not benchmarked yet (add a benchmark: directive to the rule to include them)
    "raw_conversion/thermoraw": (r"^thermoraw_(?P<wc>.+)$", 8),
    "inference/call_families": (r"^call_families$", 1),
}
# Order of the steps in the tables (pipeline order)
ORDER = list(STEPS)
PER_SAMPLE = ["raw_conversion/thermoraw", "diann/search", "inference/build_graph",
              "inference/noisy_or", "inference/final_report"]
LABELS = {
    "species_id/diaumpire": "DIA-Umpire SE (pseudo-MS/MS)",
    "species_id/diatracer": "diaTracer (pseudo-MS/MS)",
    "species_id/msfragger": "MSFragger pass-1 search",
    "species_id/philosopher": "Philosopher FDR filtering",
    "diann/library_generation": "DIA-NN library prediction (per species)",
    "diann/search": "DIA-NN targeted search",
    "inference/build_graph": "Peptide-protein graph",
    "inference/noisy_or": "Noisy-OR belief propagation",
    "inference/final_report": "Per-sample AMR report",
    "raw_conversion/thermoraw": "RAW to mzML conversion",
    "inference/call_families": "Family calls",
}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--results", default="results", help="results_dir of the run")
    p.add_argument("--out", default=None, help="output directory (default: <results>/benchmarks/summary)")
    p.add_argument("--graph-stats", default=None, help="graph_stats.tsv of visualize_graph, for the scaling table")
    p.add_argument("--threads", nargs="*", default=[], metavar="STEP=N",
                   help="override the threads of a step, e.g. diann/search=16 (if the rules were changed)")
    return p.parse_args()


def classify(path: Path, bench_dir: Path):
    """(step, wildcard, method) of one benchmark file, or None if it matches no known step."""
    group = path.parent.relative_to(bench_dir).as_posix()
    for step, (pattern, _) in STEPS.items():
        if not step.startswith(group + "/"):
            continue
        m = re.match(pattern, path.stem)
        if m:
            method = m.group(1) if "msfragger" in step or "philosopher" in step else None
            return step, m.groupdict().get("wc"), method
    return None


def load_jobs(bench_dir: Path, threads: dict) -> pd.DataFrame:
    rows, unknown = [], []
    for path in sorted(bench_dir.rglob("*.tsv")):
        if "summary" in path.parts:
            continue
        hit = classify(path, bench_dir)
        if hit is None:
            unknown.append(path)
            continue
        step, wc, method = hit
        df = pd.read_csv(path, sep="\t")
        # benchmark: repeat("...", n) writes n rows; keep all, the summary uses the median per job
        df["repeat"] = range(len(df))
        df["step"], df["wildcard"], df["method"] = step, wc, method
        df["threads"] = threads.get(step, STEPS[step][1])
        rows.append(df)
    if unknown:
        print(f"[summarize_benchmarks] ignored {len(unknown)} files of unknown steps, e.g. {unknown[0]}",
              file=sys.stderr)
    if not rows:
        sys.exit(f"no benchmark files found under {bench_dir}")
    jobs = pd.concat(rows, ignore_index=True)
    for col in ["s", "max_rss", "max_vms", "max_uss", "max_pss", "io_in", "io_out", "mean_load", "cpu_time"]:
        if col in jobs:
            jobs[col] = pd.to_numeric(jobs[col], errors="coerce")   # "-" for values Snakemake could not measure
    jobs["cpu_efficiency"] = jobs["cpu_time"] / (jobs["s"] * jobs["threads"])
    return jobs


def summarize(jobs: pd.DataFrame) -> pd.DataFrame:
    per_job = jobs.groupby(["step", "method", "wildcard"], dropna=False).median(numeric_only=True).reset_index()
    g = per_job.groupby(["step", "method"], dropna=False)
    out = pd.DataFrame({
        "jobs": g.size(),
        "threads": g["threads"].first(),
        "wall_median_min": g["s"].median() / 60,
        "wall_q1_min": g["s"].quantile(0.25) / 60,
        "wall_q3_min": g["s"].quantile(0.75) / 60,
        "wall_max_min": g["s"].max() / 60,
        "wall_total_h": g["s"].sum() / 3600,
        "cpu_total_h": g["cpu_time"].sum() / 3600,
        "rss_median_gb": g["max_rss"].median() / 1024,
        "rss_max_gb": g["max_rss"].max() / 1024,
        "cpu_efficiency_median": g["cpu_efficiency"].median(),
    }).reset_index()
    out["order"] = out["step"].map(ORDER.index)
    return out.sort_values(["order", "method"], na_position="first").drop(columns="order")


def per_sample(jobs: pd.DataFrame) -> pd.DataFrame:
    sub = jobs[jobs["step"].isin(PER_SAMPLE)]
    if sub.empty:
        return pd.DataFrame()
    wide = (sub.groupby(["wildcard", "step"])["s"].median().unstack("step") / 60).add_suffix("_min")
    wide["per_sample_total_min"] = wide.sum(axis=1, min_count=1)
    return wide.reset_index().rename(columns={"wildcard": "Sample_ID"})


def to_latex(summary: pd.DataFrame) -> str:
    lines = [r"\begin{tabular}{lrrrrrr}", r"\toprule",
             r"Step & Jobs & Threads & Wall time [min] & CPU [h] & Peak RSS [GB] & CPU eff. \\",
             r" & & & median (IQR) & total & median / max & median \\", r"\midrule"]
    for _, r in summary.iterrows():
        label = LABELS.get(r["step"], r["step"]) + (f" ({r['method']})" if isinstance(r["method"], str) else "")
        label = label.replace("_", r"\_")
        lines.append(
            f"{label} & {int(r['jobs'])} & {int(r['threads'])} & "
            f"{r['wall_median_min']:.1f} ({r['wall_q1_min']:.1f}--{r['wall_q3_min']:.1f}) & "
            f"{r['cpu_total_h']:.1f} & {r['rss_median_gb']:.1f} / {r['rss_max_gb']:.1f} & "
            f"{r['cpu_efficiency_median']:.2f} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines) + "\n"


def scaling(jobs: pd.DataFrame, graph_stats: Path) -> pd.DataFrame:
    stats = pd.read_csv(graph_stats, sep="\t", dtype={"Sample_ID": str})
    sub = jobs[jobs["step"].isin(["inference/build_graph", "inference/noisy_or", "diann/search"])]
    wide = sub.groupby(["wildcard", "step"])[["s", "max_rss"]].median().unstack("step")
    wide.columns = [f"{step.split('/')[-1]}_{col}" for col, step in wide.columns]
    keep = [c for c in ["Sample_ID", "peptides", "proteins", "edges", "shared_peptides",
                        "largest_component_proteins"] if c in stats]
    return stats[keep].merge(wide, left_on="Sample_ID", right_index=True, how="inner")


def main():
    args = parse_args()
    results = Path(args.results)
    bench_dir = results / "benchmarks"
    out = Path(args.out) if args.out else bench_dir / "summary"
    out.mkdir(parents=True, exist_ok=True)
    threads = dict(t.split("=", 1) for t in args.threads)
    threads = {k: int(v) for k, v in threads.items()}

    jobs = load_jobs(bench_dir, threads)
    jobs.to_csv(out / "benchmark_jobs.tsv", sep="\t", index=False)
    summary = summarize(jobs)
    summary.to_csv(out / "benchmark_summary.tsv", sep="\t", index=False, float_format="%.3f")
    (out / "benchmark_summary.tex").write_text(to_latex(summary))
    ps = per_sample(jobs)
    if not ps.empty:
        ps.to_csv(out / "benchmark_per_sample.tsv", sep="\t", index=False, float_format="%.2f")
    if args.graph_stats:
        scaling(jobs, Path(args.graph_stats)).to_csv(out / "benchmark_scaling.tsv", sep="\t", index=False)

    print(summary.to_string(index=False, float_format=lambda x: f"{x:.2f}"))
    total_cpu = jobs.groupby(["step", "method", "wildcard"], dropna=False)["cpu_time"].median().sum() / 3600
    print(f"\n{len(jobs)} benchmark rows, {total_cpu:.1f} CPU hours in benchmarked steps -> {out}")


if __name__ == "__main__":
    main()
