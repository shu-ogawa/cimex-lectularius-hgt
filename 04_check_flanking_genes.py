#!/usr/bin/env python3
"""
HGT候補遺伝子の前後(隣接遺伝子)が宿主由来の典型的な遺伝子構造で
挟まれているかを確認する。

v2: 候補のqseqidからタンパク質accessionを抽出し、GFF中のCDS行から
protein_id属性でゲノム上の位置を逆引きしてから、その位置を基準に
前後のgene行を探す方式。
"""
import argparse
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

PROTEIN_ID_RE = re.compile(r"cds_((?:XP|NP|WP|YP)_[\d.]+)")


def extract_protein_id(qseqid: str):
    m = PROTEIN_ID_RE.search(qseqid)
    return m.group(1) if m else None


def parse_gff(gff_path: Path):
    genes_by_contig = defaultdict(list)
    protein_location = {}

    with open(gff_path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            contig, _, feature, start, end, _, strand, _, attrs = fields
            attr_dict = {}
            for kv in attrs.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attr_dict[k] = v

            if feature == "gene":
                gene_id = attr_dict.get("ID")
                if gene_id:
                    genes_by_contig[contig].append({
                        "gene_id": gene_id, "start": int(start), "end": int(end), "strand": strand,
                    })
            elif feature == "CDS":
                protein_id = attr_dict.get("protein_id")
                if protein_id:
                    s, e = int(start), int(end)
                    if protein_id in protein_location:
                        pc, ps, pe = protein_location[protein_id]
                        protein_location[protein_id] = (contig, min(ps, s), max(pe, e))
                    else:
                        protein_location[protein_id] = (contig, s, e)

    for contig in genes_by_contig:
        genes_by_contig[contig].sort(key=lambda g: g["start"])
    return genes_by_contig, protein_location


def find_flanking_by_position(genes_by_contig, contig, target_start, target_end, n_flank=3):
    genes = genes_by_contig.get(contig, [])
    upstream = [g for g in genes if g["end"] < target_start]
    downstream = [g for g in genes if g["start"] > target_end]
    upstream = upstream[-n_flank:] if upstream else []
    downstream = downstream[:n_flank] if downstream else []
    return upstream, downstream


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--n-flank", type=int, default=3)
    parser.add_argument("--outdir", default="../results")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    candidates = pd.read_csv(args.candidates)
    print("GFFを解析中(数十秒かかることがあります)...")
    genes_by_contig, protein_location = parse_gff(Path(args.gff))
    print(f"  gene数: {sum(len(v) for v in genes_by_contig.values())}, "
          f"CDS/protein_id数: {len(protein_location)}")

    records = []
    for qseqid in candidates["gene_id"]:
        protein_id = extract_protein_id(qseqid)
        if protein_id is None:
            records.append({"gene_id": qseqid, "status": "protein_id_parse_failed"})
            continue
        if protein_id not in protein_location:
            records.append({"gene_id": qseqid, "protein_id": protein_id, "status": "protein_id_not_in_gff"})
            continue

        contig, start, end = protein_location[protein_id]
        upstream, downstream = find_flanking_by_position(genes_by_contig, contig, start, end, args.n_flank)

        records.append({
            "gene_id": qseqid,
            "protein_id": protein_id,
            "status": "found",
            "contig": contig,
            "candidate_start": start,
            "candidate_end": end,
            "n_upstream_found": len(upstream),
            "n_downstream_found": len(downstream),
            "upstream_genes": ";".join(g["gene_id"] for g in upstream),
            "downstream_genes": ";".join(g["gene_id"] for g in downstream),
            "nearest_upstream_distance_bp": (start - upstream[-1]["end"]) if upstream else None,
            "nearest_downstream_distance_bp": (downstream[0]["start"] - end) if downstream else None,
        })

    result = pd.DataFrame(records)
    out_path = outdir / "flanking_check.csv"
    result.to_csv(out_path, index=False)

    print(f"\n隣接遺伝子チェック結果を {out_path} に出力しました。")
    found = result[result["status"] == "found"] if "status" in result.columns else pd.DataFrame()
    print(f"位置が特定できた候補: {len(found)} / {len(result)} 件")
    if len(found):
        print(found[["gene_id", "contig", "n_upstream_found", "n_downstream_found",
                      "nearest_upstream_distance_bp", "nearest_downstream_distance_bp"]].to_string(index=False))


if __name__ == "__main__":
    main()