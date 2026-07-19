#!/usr/bin/env python3
"""
NCBI Entrez / Datasets を使って、README記載の未確定アクセッション
(LL株ゲノム、SyClec株ゲノム)を実行時に解決・確認するスクリプト。

要ネットワーク接続。ローカル環境で実行すること。

使い方:
    python 01_resolve_accessions.py --email your_email@example.com
"""
import argparse
import json
import subprocess
import sys

from Bio import Entrez


def search_bioproject_assemblies(bioproject_id: str):
    """BioProject IDに紐づくAssembly accessionを検索する"""
    handle = Entrez.esearch(db="assembly", term=f"{bioproject_id}[BioProject]")
    record = Entrez.read(handle)
    handle.close()
    return record["IdList"]


def assembly_uid_to_accession(uid: str):
    handle = Entrez.esummary(db="assembly", id=uid, report="full")
    record = Entrez.read(handle, validate=False)
    handle.close()
    doc = record["DocumentSummarySet"]["DocumentSummary"][0]
    return {
        "accession": doc.get("AssemblyAccession"),
        "name": doc.get("AssemblyName"),
        "organism": doc.get("Organism"),
        "submitter": doc.get("SubmitterOrganization"),
        "release_date": doc.get("SubmissionDate"),
    }


def search_taxon_assemblies_via_datasets(taxon_name: str):
    """NCBI Datasets CLIで分類群名から公開ゲノム一覧を取得(datasets CLIが必要)"""
    try:
        result = subprocess.run(
            ["datasets", "summary", "genome", "taxon", taxon_name, "--as-json-lines"],
            capture_output=True, text=True, check=True,
        )
        assemblies = [json.loads(line) for line in result.stdout.strip().split("\n") if line]
        return assemblies
    except FileNotFoundError:
        print("警告: `datasets` CLIが見つかりません。インストールしてください。", file=sys.stderr)
        return []
    except subprocess.CalledProcessError as e:
        print(f"datasets CLI エラー: {e.stderr}", file=sys.stderr)
        return []


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--email", required=True, help="NCBI Entrezに必須のメールアドレス")
    args = parser.parse_args()

    Entrez.email = args.email

    print("=" * 60)
    print("1. Harlan株(PRJNA1165749)のAssembly accessionを確認")
    print("=" * 60)
    uids = search_bioproject_assemblies("PRJNA1165749")
    if not uids:
        print("  見つかりませんでした。BioProject IDを再確認してください。")
    for uid in uids:
        info = assembly_uid_to_accession(uid)
        print(f"  -> {info}")

    print()
    print("=" * 60)
    print("2. LL株(Haberkorn et al. 2025, G3)のAssembly accessionを検索")
    print("=" * 60)
    # 著者名・論文名の断片で検索(BioProject番号が不明なため)
    handle = Entrez.esearch(
        db="assembly",
        term='Cimex lectularius[Organism] AND ("LL strain" OR "London Lab")',
    )
    record = Entrez.read(handle)
    handle.close()
    if not record["IdList"]:
        print("  ヒットなし。NCBI Genomeページを手動確認:")
        print("  https://www.ncbi.nlm.nih.gov/data-hub/genome/?taxon=42066")
    for uid in record["IdList"]:
        info = assembly_uid_to_accession(uid)
        print(f"  -> {info}")

    print()
    print("=" * 60)
    print("3. Symbiopectobacterium の全登録株を確認")
    print("=" * 60)
    assemblies = search_taxon_assemblies_via_datasets("Symbiopectobacterium")
    if assemblies:
        for a in assemblies:
            acc = a.get("accession")
            org = a.get("organism", {}).get("organism_name")
            biosample = a.get("assembly_info", {}).get("biosample", {}).get("description", {}).get("title", "")
            print(f"  {acc}\t{org}\t{biosample}")
    else:
        print("  datasets CLIで取得できませんでした。手動確認:")
        print("  https://www.ncbi.nlm.nih.gov/datasets/genome/?taxon=Symbiopectobacterium")

    print()
    print("確認した正しいaccessionを 02_download_genomes.py の ACCESSIONS 辞書に反映してください。")


if __name__ == "__main__":
    main()
