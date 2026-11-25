#!/usr/bin/env python3
"""Compare simulated truth with edgeR and DESeq2 calls at a fixed FDR cutoff."""
import argparse
import csv
import math
from pathlib import Path


def read_table(path, required):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or not set(required) <= set(reader.fieldnames):
            raise ValueError(f"{path}: expected columns {', '.join(required)}")
        rows = list(reader)
    ids = [row["id"] for row in rows]
    if not ids or any(not value for value in ids) or len(ids) != len(set(ids)):
        raise ValueError(f"{path}: missing or duplicate gene ids")
    return {row["id"]: row for row in rows}


def safe_ratio(a, b):
    return a / b if b else float("nan")


def fmt(value):
    return f"{value:.4f}" if math.isfinite(value) else "NA"


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--edger", required=True)
    parser.add_argument("--deseq2", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--fdr", type=float, default=0.05)
    args = parser.parse_args()
    if not 0 < args.fdr < 1:
        parser.error("--fdr must be between 0 and 1")

    truth = read_table(args.counts, ("id", "status", "filter"))
    for gene, row in truth.items():
        if row["status"] not in ("changed", "unchanged") or row["filter"] not in ("pass", "fail"):
            raise ValueError(f"{gene}: invalid truth status/filter")
    methods = {
        "edgeR": read_table(args.edger, ("id", "FDR", "status", "filter")),
        "DESeq2": read_table(args.deseq2, ("id", "FDR", "status", "filter")),
    }
    for method, rows in methods.items():
        if not set(rows) <= set(truth):
            raise ValueError(f"{method}: result ids missing from truth")
        for gene, row in rows.items():
            if (row["status"], row["filter"]) != (truth[gene]["status"], truth[gene]["filter"]):
                raise ValueError(f"{method}: truth metadata differs for {gene}")

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    calls = []
    stats = {}
    for method, rows in methods.items():
        labels = []
        tested_labels = []
        for gene, source in truth.items():
            row = rows.get(gene)
            fdr = float(row["FDR"]) if row else float("nan")
            if row and (not math.isfinite(fdr) or not 0 <= fdr <= 1):
                raise ValueError(f"{method}: invalid FDR for {gene}")
            changed = source["status"] == "changed"
            called = bool(row) and fdr < args.fdr
            label = ("TP" if changed else "FP") if called else ("FN" if changed else "TN")
            labels.append(label)
            if row:
                tested_labels.append(label)
            calls.append((method, gene, source["status"], source["filter"],
                          int(bool(row)), f"{fdr:.4g}" if row else "NA", label))
        stats[method] = (labels, tested_labels)

    summary = []
    for method, (all_labels, tested_labels) in stats.items():
        for scope, labels in (("all_genes", all_labels), ("tested_genes", tested_labels)):
            tp, fp, tn, fn = (labels.count(label) for label in ("TP", "FP", "TN", "FN"))
            precision = safe_ratio(tp, tp + fp)
            recall = safe_ratio(tp, tp + fn)
            specificity = safe_ratio(tn, tn + fp)
            f1 = safe_ratio(2 * tp, 2 * tp + fp + fn)
            balanced = (recall + specificity) / 2
            summary.append((method, scope, len(labels), tp, fp, tn, fn,
                            fmt(precision), fmt(recall), fmt(specificity), fmt(f1), fmt(balanced)))
    write_tsv(out / "summary.tsv",
              ("method", "scope", "genes", "TP", "FP", "TN", "FN",
               "precision", "recall", "specificity", "F1", "balanced_accuracy"), summary)
    write_tsv(out / "calls.tsv", ("method", "id", "status", "simulation_filter",
                                   "tested", "FDR", "classification"), calls)
    print((out / "summary.tsv").read_text(), end="")


if __name__ == "__main__":
    main()
