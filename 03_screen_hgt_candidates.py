#!/usr/bin/env python3
"""
宿主CDS配列を共生細菌プロテオームに対してDIAMOND BLASTXでスクリーニングし、
「細菌ヒットが強く、かつ真核生物ヒットが弱い」候補遺伝子を抽出する。

要: DIAMONDインストール済み、02_download_genomes.py 実行済み。

使い方:
    python 03_screen_hgt_candidates.py \\
        --host-cds ../data/host/GCF_000648675.2/ncbi_dataset/data/GCF_000648675.2/cds_from_genomic.fna \\
        --symbiont-dir ../data/symbiont \\
        --outdir ../results
"""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

BLAST_COLUMNS = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
]


def build_diamond_db(protein_fasta: Path, db_path: Path):
    cmd = ["diamond", "makedb", "--in", str(protein_fasta), "-d", str(db_path)]
    print(f"  DB構築: {' '.join(cmd)}")
    subprocess.run(cmd, check=True)


def run_diamond_blastx(query_fasta: Path, db_path: Path, out_tsv: Path,
                        evalue: float = 1e-10, max_target_seqs: int = 5):
    cmd = [
        "diamond", "blastx",
        "-q", str(query_fasta),
        "-d", str(db_path),
        "-o", str(out_tsv),
        "-e", str(evalue),
        "-k", str(max_target_seqs),
        "-f", "6", *BLAST_COLUMNS,
        "--sensitive",
    ]
    print(f"  検索実行: {' '.join(cmd)}")
    subprocess.run(cmd, check=True)


def load_hits(tsv_path: Path) -> pd.DataFrame:
    if not tsv_path.exists() or tsv_path.stat().st_size == 0:
        return pd.DataFrame(columns=BLAST_COLUMNS)
    return pd.read_csv(tsv_path, sep="\t", names=BLAST_COLUMNS)


def find_hgt_candidates(bacterial_hits: pd.DataFrame, eukaryote_hits: pd.DataFrame,
                         min_pident: float = 40.0, min_bitscore_ratio: float = 1.5) -> pd.DataFrame:
    """
    候補判定ロジック:
    - 細菌ヒットのbitscoreが、同じクエリの最良の真核生物ヒットのbitscoreより
      min_bitscore_ratio倍以上高い(真核生物ヒットが無ければ自動的に候補)
    - 同一の類似度(pident)が min_pident 以上
    """
    best_bac = bacterial_hits.sort_values("bitscore", ascending=False).groupby("qseqid").first()
    best_euk = eukaryote_hits.sort_values("bitscore", ascending=False).groupby("qseqid").first()

    candidates = []
    for qid, row in best_bac.iterrows():
        if row["pident"] < min_pident:
            continue
        euk_score = best_euk.loc[qid, "bitscore"] if qid in best_euk.index else 0
        if euk_score == 0 or row["bitscore"] >= euk_score * min_bitscore_ratio:
            candidates.append({
                "gene_id": qid,
                "best_bacterial_hit": row["sseqid"],
                "bacterial_pident": row["pident"],
                "bacterial_bitscore": row["bitscore"],
                "best_eukaryote_bitscore": euk_score,
            })
    return pd.DataFrame(candidates)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host-cds", required=True, help="宿主のCDS FASTA (cds_from_genomic.fna)")
    parser.add_argument("--symbiont-dir", required=True, help="共生細菌プロテオームのディレクトリ")
    parser.add_argument("--eukaryote-ref", default=None,
                         help="真核生物対照プロテオーム(例: 近縁昆虫のタンパク質セット)。"
                              "指定しない場合は細菌ヒットのみで判定(推奨: 指定すること)")
    parser.add_argument("--outdir", default="../results")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    host_cds = Path(args.host_cds)

    symbiont_dir = Path(args.symbiont_dir)
    protein_files = list(symbiont_dir.rglob("protein.faa"))
    if not protein_files:
        print(f"エラー: {symbiont_dir} 以下に protein.faa が見つかりません。"
              "02_download_genomes.py を先に実行してください。", file=sys.stderr)
        sys.exit(1)

    all_bacterial_hits = []
    for protein_fasta in protein_files:
        label = protein_fasta.parent.name
        db_path = outdir / f"{label}_db"
        out_tsv = outdir / f"hits_{label}.tsv"
        build_diamond_db(protein_fasta, db_path)
        run_diamond_blastx(host_cds, db_path, out_tsv)
        hits = load_hits(out_tsv)
        hits["symbiont_source"] = label
        all_bacterial_hits.append(hits)

    bacterial_hits = pd.concat(all_bacterial_hits, ignore_index=True) if all_bacterial_hits else pd.DataFrame(columns=BLAST_COLUMNS)

    if args.eukaryote_ref:
        euk_db = outdir / "eukaryote_ref_db"
        euk_tsv = outdir / "hits_eukaryote_ref.tsv"
        build_diamond_db(Path(args.eukaryote_ref), euk_db)
        run_diamond_blastx(host_cds, euk_db, euk_tsv)
        eukaryote_hits = load_hits(euk_tsv)
    else:
        print("警告: --eukaryote-ref 未指定。真核生物側の対照無しでは偽陽性が増えます。")
        eukaryote_hits = pd.DataFrame(columns=BLAST_COLUMNS)

    candidates = find_hgt_candidates(bacterial_hits, eukaryote_hits)
    candidates_path = outdir / "hgt_candidates.csv"
    candidates.to_csv(candidates_path, index=False)
    print(f"\n候補遺伝子 {len(candidates)} 件を {candidates_path} に出力しました。")
    print("次のステップ: 04_check_flanking_genes.py で隣接遺伝子を確認してください。")


if __name__ == "__main__":
    main()
