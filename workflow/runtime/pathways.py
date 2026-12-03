"""Exploratory human Hallmark enrichment from the saved DESeq2 rankings."""

import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

COLLECTION = "MSigDB Hallmark 2026.2.Hs"
COLLECTION_URL = "https://docs.gsea-msigdb.org/MSigDB/Release_Notes/MSigDB_2026.2.Hs/"
GMT_SHA256 = "a26578a72aed3171fffce4d2cda8672c41783f4deb7a3743f16b3f5af82b355e"
GSEAPY_VERSION = "1.3.1"
FDR = .05
SETTINGS = dict(method="multilevel", weight=1, permutation_num=1000, sample_size=101,
                eps=1e-30, seed=20261123, min_size=15, max_size=500, ascending=None,
                threads=1, outdir=None, no_plot=True)
FIELDS = ("analysis", "gene_set", "enrichment_score", "normalized_enrichment_score",
          "permutation_p_value", "fdr_q_value", "genes_matched", "genes_in_set")


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def validate(gmt):
    if sha256(gmt) != GMT_SHA256:
        raise ValueError(f"Expected the pinned NCBI Gene ID file for {COLLECTION}.")
    try:
        import gseapy
    except ImportError as error:
        raise ValueError(f"Install gseapy=={GSEAPY_VERSION} to run Hallmark enrichment.") from error
    if gseapy.__version__ != GSEAPY_VERSION:
        raise ValueError(f"Expected gseapy=={GSEAPY_VERSION}, got {gseapy.__version__}.")
    return gseapy


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def ranks(path):
    ranking, seen = [], set()
    for row in table(path):
        identifier = row["gene_id"]
        if not identifier.isascii() or not identifier.isdecimal() or identifier in seen:
            return []
        seen.add(identifier)
        if row["stat"] in ("NA", "NaN", ""):
            continue
        statistic = float(row["stat"])
        if math.isfinite(statistic):
            ranking.append((identifier, statistic))
    return sorted(ranking, key=lambda row: (-row[1], int(row[0])))


def enrichment(gseapy, gmt, ranking, label):
    import pandas as pd

    candidates = {gene for gene, _ in ranking}
    sets = {}
    for line in gmt.read_text(encoding="utf-8").splitlines():
        name, _, *genes = line.split("\t")
        unique = set(genes)
        if SETTINGS["min_size"] <= len(candidates & unique) <= SETTINGS["max_size"]:
            sets[name] = genes
    if not sets:
        return []
    fit = gseapy.prerank(rnk=pd.DataFrame(ranking), gene_sets=sets, **SETTINGS)
    if list(fit.ranking.index) != [gene for gene, _ in ranking]:
        raise ValueError("GSEApy changed the saved rank order.")
    rows = []
    for term, result in fit.results.items():
        row = dict(zip(FIELDS, (
            label, term, result["es"], result["nes"], result["pval"], result["fdr"],
            len(result["matched_genes"].split(";")), len(set(sets[term])),
        )))
        if not all(math.isfinite(float(row[name])) for name in FIELDS[2:6]):
            raise ValueError(f"Nonfinite enrichment result for {term}.")
        rows.append(row)
    return sorted(rows, key=lambda row: (row["fdr_q_value"], row["gene_set"]))


def analyze(work, output, gmt, rscript, env, checkpoints=None):
    if gmt is None:
        return None
    gseapy = validate(gmt)
    summary = json.loads((work / "summary.json").read_text(encoding="utf-8"))
    cohort = json.loads((work / "cohort.json").read_text(encoding="utf-8"))
    if summary["status"] != "fit":
        return None
    organisms = cohort.get("organisms") or []
    if not organisms and "Homo_sapiens.gene_info" in (cohort.get("sources", {}).get("gene_annotation") or ""):
        organisms = ["Homo sapiens"]  # archived reports used the annotation URL
    if organisms != ["Homo sapiens"] or summary["method"] != "DESeq2":
        return {"reason": "Hallmark requires a human DESeq2 fit with NCBI Gene IDs."}
    ranking = ranks(work / "results.tsv")
    primary = enrichment(gseapy, gmt, ranking, "Full fit") if ranking else []
    if not primary:
        return {"reason": "The saved Wald ranks did not cover an eligible Hallmark gene set."}
    rows = primary[:]
    stable = {row["gene_set"] for row in primary if row["fdr_q_value"] <= FDR}
    directions = {row["gene_set"]: row["normalized_enrichment_score"] for row in primary}
    ledger = work / "refit-status.tsv"
    refits = table(ledger) if ledger.is_file() else []
    directory = checkpoints or work / ".sensitivity"
    identity = directory / "identity.json"
    if identity.is_file():
        expected = json.loads(identity.read_text(encoding="utf-8"))["sha256"]["results.tsv"]
        if sha256(work / "results.tsv") != expected:
            raise ValueError("The primary result changed after these refits were prepared.")
    completed = 0
    pairs = {row["unit"]: row for row in cohort.get("verified_pairs", [])}
    with TemporaryDirectory(prefix="geo-hallmark-") as temporary:
        ranked = Path(temporary) / "refit.tsv"
        for index, row in enumerate(refits, 1):
            if row["status"] != "complete":
                continue
            checkpoint = directory / f"{index}.rds"
            if sha256(checkpoint) != row.get("checkpoint_sha256"):
                raise ValueError(f"Checkpoint {index} changed after the refit completed.")
            subprocess.run(
                [rscript, "--vanilla", "-e",
                 'a <- commandArgs(TRUE); x <- readRDS(a[1]); '
                 'write.table(data.frame(gene_id=rownames(x), stat=x$stat), a[2], '
                 'sep="\t", row.names=FALSE, quote=TRUE)',
                 str(checkpoint), str(ranked)], env=env, check=True,
            )
            reduced = ranks(ranked)
            if not reduced:
                continue
            pair = pairs.get(row["omitted_unit"])
            label = (f"Leave out {pair['denominator']} / {pair['numerator']}" if pair
                     else f"Leave out pair {index}")
            sets = enrichment(gseapy, gmt, reduced, label)
            if sets:
                completed += 1
                stable.intersection_update(
                    x["gene_set"] for x in sets
                    if x["fdr_q_value"] <= FDR
                    and directions.get(x["gene_set"], 0) * x["normalized_enrichment_score"] > 0
                )
                rows.extend(sets)
    with (output / "hallmark-results.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return {"collection": COLLECTION, "collection_url": COLLECTION_URL, "gmt_sha256": GMT_SHA256,
            "software": f"GSEApy {GSEAPY_VERSION}", "settings": SETTINGS, "ranked_genes": len(ranking),
            "full_fit": primary, "stable": sorted(stable) if refits and completed == len(refits) else [],
            "refits_completed": completed, "refits_requested": len(refits)}
