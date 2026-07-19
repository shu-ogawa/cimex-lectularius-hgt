#!/usr/bin/env python3
"""
複数系統(Clec_2.1, Harlan, LL, Teikyo-u/Hiroshimaなど)のゲノムに対して
03の候補スクリーニングを個別に実行した結果を集約し、
系統ごとのHGT候補の有無を比較する(存在パターンのマトリクスを作る)。

使い方:
    python 06_compare_strains.py \\
        --results-dir ../results \\
        --strains Clec_2.1:hgt_candidates_Clec21.csv Harlan:hgt_candidates_Harlan.csv LL:hgt_candidates_LL.csv \\
        --outdir ../results
"""
import argparse
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", required=True)
    parser.add_argument(
        "--strains", nargs="+", required=True,
        help='系統名:CSVファイル名のペアを空白区切りで指定 (例: Harlan:hgt_candidates_Harlan.csv)',
    )
    parser.add_argument("--outdir", default="../results")
    args = parser.parse_args()

    results_dir = Path(args.results_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    strain_sets = {}
    for pair in args.strains:
        strain, filename = pair.split(":", 1)
        path = results_dir / filename
        if not path.exists():
            print(f"警告: {path} が見つかりません。スキップします。")
            continue
        df = pd.read_csv(path)
        strain_sets[strain] = set(df["gene_id"]) if "gene_id" in df.columns else set()

    all_genes = sorted(set().union(*strain_sets.values())) if strain_sets else []
    matrix = pd.DataFrame(
        {strain: [gene in genes for gene in all_genes] for strain, genes in strain_sets.items()},
        index=all_genes,
    )
    matrix.index.name = "gene_id"

    out_path = outdir / "strain_comparison_matrix.csv"
    matrix.to_csv(out_path)
    print(f"系統間比較マトリクスを {out_path} に出力しました。")
    print()
    print(matrix.sum(axis=0).rename("候補遺伝子数(系統ごと)"))

    # 全系統共通 / 系統特異的の分類
    if len(strain_sets) > 1:
        core = matrix[matrix.all(axis=1)]
        print(f"\n全系統に共通するHGT候補: {len(core)} 件")
        for strain in strain_sets:
            unique_to_strain = matrix[matrix[strain] & ~matrix.drop(columns=[strain]).any(axis=1)]
            print(f"{strain} 系統に特異的な候補: {len(unique_to_strain)} 件")


if __name__ == "__main__":
    main()
