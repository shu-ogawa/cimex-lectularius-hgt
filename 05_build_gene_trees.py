#!/usr/bin/env python3
"""
HGT候補遺伝子ごとに、候補配列+関連配列を集めてMAFFTでアラインメント、
IQ-TREEで系統樹を推定し、候補配列が細菌クレード内にネストしているか検証する。
"""
import argparse
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

PROTEIN_ID_RE = re.compile(r"cds_((?:XP|NP|WP|YP)_[\d.]+)")


def extract_protein_id(qseqid: str):
    m = PROTEIN_ID_RE.search(qseqid)
    return m.group(1) if m else qseqid


def run_mafft(input_fasta: Path, output_fasta: Path):
    cmd = ["mafft", "--auto", str(input_fasta)]
    print(f"  MAFFT実行: {' '.join(cmd)}")
    with open(output_fasta, "w") as out_f:
        subprocess.run(cmd, stdout=out_f, check=True, shell=True)


def run_iqtree(alignment_fasta: Path, prefix: Path, bootstrap: int = 1000):
    cmd = [
        "iqtree3", "-s", str(alignment_fasta),
        "-m", "MFP",
        "-bb", str(bootstrap),
        "-nt", "AUTO",
        "-pre", str(prefix),
        "-redo",
    ]
    print(f"  IQ-TREE実行: {' '.join(cmd)}")
    subprocess.run(cmd, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--seq-dir", required=True)
    parser.add_argument("--outdir", default="../results/trees")
    parser.add_argument("--bootstrap", type=int, default=1000)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    candidates = pd.read_csv(args.candidates)
    seq_dir = Path(args.seq_dir)

    summary = []
    for gene_id in candidates["gene_id"]:
        protein_id = extract_protein_id(gene_id)
        input_fasta = seq_dir / f"{protein_id}.fasta"
        if not input_fasta.exists():
            print(f"  [スキップ] {input_fasta} が見つかりません。")
            summary.append({"gene_id": gene_id, "protein_id": protein_id, "status": "missing_input"})
            continue

        aligned = outdir / f"{protein_id}_aligned.fasta"
        run_mafft(input_fasta, aligned)

        prefix = outdir / protein_id
        try:
            run_iqtree(aligned, prefix, bootstrap=args.bootstrap)
            summary.append({"gene_id": gene_id, "protein_id": protein_id, "status": "done",
                             "treefile": str(prefix) + ".treefile"})
        except subprocess.CalledProcessError as e:
            print(f"  IQ-TREE失敗: {protein_id} ({e})", file=sys.stderr)
            summary.append({"gene_id": gene_id, "protein_id": protein_id, "status": "iqtree_failed"})

    summary_df = pd.DataFrame(summary)
    summary_path = outdir / "tree_build_summary.csv"
    summary_df.to_csv(summary_path, index=False)
    print(f"\n完了。サマリを {summary_path} に出力しました。")


if __name__ == "__main__":
    main()