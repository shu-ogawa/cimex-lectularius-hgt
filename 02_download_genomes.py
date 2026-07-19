#!/usr/bin/env python3
"""
NCBI Datasets CLIを使って、宿主(Cimex lectularius)と共生細菌の
ゲノム・CDS・タンパク質配列を一括ダウンロードする。

要ネットワーク接続・`datasets` CLIインストール済み。

使い方:
    python 02_download_genomes.py --outdir ../data
"""
import argparse
import subprocess
import sys
import zipfile
from pathlib import Path

# 01_resolve_accessions.py で確認したaccessionをここに反映すること。
# "TBD_" で始まるものは未確定 = 実行前に必ず更新が必要。
ACCESSIONS = {
    "host": {
        "Clec_2.1_refseq":     "GCF_000648675.2",   # 2016年当時の断片化リファレンス(比較基準)
        "Harlan_2024":         "GCA_049903775.1",
        "LL_2025":             "GCA_050655605.1",
        "outgroup_Rhynocoris":  "GCA_040020575.1",
    },
    "symbiont": {
        "Wolbachia_wCle":       "GCF_000829315.1",
        "Symbiopectobacterium_type": "GCA_019797845.1",
    },
}


def download_assembly(accession: str, outdir: Path, include=("genome", "protein", "cds", "gff3")):
    """`datasets download genome accession` でゲノム一式を取得しZIPを展開する"""
    if accession.startswith("TBD_"):
        print(f"  [スキップ] {accession} は未確定です。01_resolve_accessions.py で確認してください。")
        return None

    zip_path = outdir / f"{accession}.zip"
    include_arg = ",".join(include)
    cmd = [
        "datasets", "download", "genome", "accession", accession,
        "--include", include_arg,
        "--filename", str(zip_path),
    ]
    print(f"  実行: {' '.join(cmd)}")
    try:
        subprocess.run(cmd, check=True)
    except FileNotFoundError:
        print("エラー: `datasets` CLIが見つかりません。", file=sys.stderr)
        sys.exit(1)
    except subprocess.CalledProcessError as e:
        print(f"  ダウンロード失敗: {accession} ({e})", file=sys.stderr)
        return None

    extract_dir = outdir / accession
    with zipfile.ZipFile(zip_path, "r") as zf:
        zf.extractall(extract_dir)
    print(f"  -> 展開先: {extract_dir}")
    return extract_dir


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", default="../data", help="出力先ディレクトリ")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("宿主ゲノムのダウンロード")
    print("=" * 60)
    for label, acc in ACCESSIONS["host"].items():
        print(f"[{label}] {acc}")
        download_assembly(acc, outdir / "host")

    print()
    print("=" * 60)
    print("共生細菌ゲノムのダウンロード")
    print("=" * 60)
    for label, acc in ACCESSIONS["symbiont"].items():
        print(f"[{label}] {acc}")
        download_assembly(acc, outdir / "symbiont")

    print()
    print("完了。data/host/ と data/symbiont/ 以下にファイルが展開されています。")
    print("次のステップ: 03_screen_hgt_candidates.py")


if __name__ == "__main__":
    main()
