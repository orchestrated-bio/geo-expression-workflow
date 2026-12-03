"""Stage public GEO evidence and run the checked paired RNA-seq workflow."""

import argparse
import csv
import gzip
import hashlib
from html import escape
import json
import math
import os
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from contextlib import contextmanager, nullcontext
from datetime import datetime, timezone
from fractions import Fraction
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic, sleep
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
from uuid import uuid4
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile

import pathways
import worked_example

ROOT = Path(__file__).resolve().parent
GEO = "https://www.ncbi.nlm.nih.gov/geo"
BUILDS = {"Homo sapiens": "GRCh38.p13", "Mus musculus": "GRCm39"}
GENE_INFO = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia"
ANNOTATIONS = "reviewed-annotations.tsv"
R_VERSION = "4.6.0"
QUARTO_VERSION = "1.11.7"
NO_NCBI_COUNTS = "GEO does not provide an NCBI raw count matrix for this series."
UNCHECKED_NCBI_COUNTS = "The NCBI count matrix could not be verified."
AUTHOR_FALLBACK = {"", NO_NCBI_COUNTS, UNCHECKED_NCBI_COUNTS}
SEQUENCING = "Expression profiling by high throughput sequencing"
NONCODING = "Non-coding RNA profiling by high throughput sequencing"
ARRAY = "Expression profiling by array"
BULK_EXPRESSION_TYPES = {SEQUENCING, NONCODING}
BULK_STRATEGIES = {"rna-seq", "ncrna-seq"}
ASSAY_ROUTES = {
    "bulk_rna_candidate": ("Bulk RNA-seq candidate", "Review the count units, independent units and paired design."),
    "array_labeled": ("Array-labeled expression", "Confirm the platform and preprocessing for an array-specific method."),
    "targeted_expression": ("Targeted expression", "Use a method for the panel and its controls."),
    "single_cell": ("Single-cell or single-nucleus expression", "Review raw cell counts and donor, sample and cell-type labels for pseudobulk."),
    "spatial": ("Spatial expression", "Use a spatial method with the tissue, region and biological replicate recorded."),
    "mixed": ("Multiple assays", "Identify the intended assay and its samples before choosing a method."),
    "non_expression": ("Non-expression assay", "Find an expression measurement for this question."),
    "other": ("Unresolved or unsupported assay", "Confirm that the deposit measures expression and identify its assay and units."),
}
QC_CHECKS = {
    "rna_integrity": "RNA integrity",
    "alignment_assignment": "Read mapping and gene assignment",
    "rrna": "Ribosomal RNA fraction",
    "strandedness": "Library strandedness",
    "gene_body_coverage": "Gene-body coverage",
}
PUBLICATION_CHECKS = {
    "paper": "Paper",
    "methods": "Methods",
    "tables": "Paper tables",
    "supplements": "Supplements",
    "metadata": "Patient or sample metadata",
}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def download(url, path):
    with urlopen(Request(url, headers={"User-Agent": "OrchestratedBio-GEO-Audit/1.0"}), timeout=45) as source, path.open("wb") as target:
        shutil.copyfileobj(source, target)


def sample_records(path):
    """Use only explicit GEO fields. Conflicting repeated fields stay unresolved."""
    records = {}
    fields = None
    for line in path.read_text(encoding="utf-8-sig", errors="replace").splitlines():
        key, separator, value = line.partition(" = ")
        if key == "^SAMPLE" and separator:
            require(re.fullmatch(r"GSM[0-9]+", value) and value not in records,
                    f"Invalid or repeated GEO sample ID: {value}")
            fields = records[value] = {}
        if fields is None or not separator:
            continue
        if key == "!Sample_characteristics_ch1":
            field, colon, label = value.partition(":")
            if not colon:
                continue
            name = field.strip().casefold()
            label = label.strip()
        elif key in ("!Sample_title", "!Sample_organism_ch1", "!Sample_source_name_ch1",
                     "!Sample_library_strategy", "!Sample_molecule_ch1"):
            name = key.removeprefix("!Sample_").removesuffix("_ch1").replace("_", " ")
            label = value.strip()
        else:
            continue
        fields[name] = label if fields.get(name, label) == label else ""
    require(records, "GEO returned no sample records")
    return records


def series_record(path, accession):
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    require(f"^SERIES = {accession}" in text.splitlines(), "GEO returned no matching series record")
    series = defaultdict(list)
    for line in text.splitlines():
        key, _, value = line.partition(" = ")
        if key.startswith("!Series_"):
            series[key.removeprefix("!Series_")].append(value)
    return dict(series)


def assay_review(series, records):
    types = sorted(set(series.get("type", [])))
    strategies = sorted({row["library strategy"] for row in records.values() if row.get("library strategy")})
    title = " ".join(series.get("title", []))
    design = " ".join(series.get("overall_design", []))
    supplements = " ".join(series.get("supplementary_file", []))
    platforms = sorted(set(series.get("platform_id", [])))
    named_types = set(types) - {"Other"}
    strategy_names = {strategy.casefold() for strategy in strategies}
    cellular_strategies = {"scrna-seq", "snrna-seq"}
    if SEQUENCING in named_types and (named_types - BULK_EXPRESSION_TYPES or len(strategy_names) > 1):
        kind = "mixed"
    elif re.search(r"\b(?:spatial (?:transcriptom|gene expression)|visium|xenium|cosmx|geomx)", title, re.I):
        kind = "spatial"
    elif (strategy_names & cellular_strategies
          or re.search(r"\b(?:single[ -](?:cell|nucle(?:us|ar|i))|scRNA[ -]?seq|snRNA[ -]?seq)\b", title, re.I)
          or re.match(r"\s*single[ -](?:cell|nucle(?:us|ar|i))\s+(?:rna|mrna|transcriptom)", design, re.I)):
        kind = "single_cell"
    elif ARRAY in types and (re.search(r"\b(?:nanostring|ncounter)\b", f"{title} {design}", re.I)
                             or re.search(r"\.rcc(?:\.gz)?(?:\s|$)", supplements, re.I)):
        kind = "targeted_expression"
    elif named_types == {ARRAY} and not strategies:
        kind = "array_labeled"
    elif SEQUENCING in named_types and strategy_names <= BULK_STRATEGIES:
        kind = "bulk_rna_candidate"
    elif named_types == {NONCODING} and strategy_names == {"rna-seq"}:
        kind = "bulk_rna_candidate"
    elif named_types and all(value.startswith(("Methylation profiling", "Genome binding/occupancy profiling"))
                             for value in named_types):
        kind = "non_expression"
    else:
        kind = "other"
    label, next_step = ASSAY_ROUTES[kind]
    return {"kind": kind, "label": label, "next_step": next_step, "series_types": types,
            "library_strategies": strategies, "platforms": platforms}


def assay_blocker(review, species):
    if review["kind"] != "bulk_rna_candidate":
        return f"{review['label']}. This assay is outside the paired bulk RNA-seq fit. {review['next_step']}"
    if len(species) != 1 or not species <= BUILDS.keys():
        return "The paired bulk RNA-seq fit requires a human or mouse series."
    return ""


def matrix_samples(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        names = next(csv.reader(handle, delimiter="\t"), [])
    require(len(names) >= 2 and names[0] == "GeneID", "The GEO file is not a GeneID-by-sample count matrix")
    require(len(set(names)) == len(names) and all(re.fullmatch(r"GSM\d+", name) for name in names[1:]),
            "The GEO count file needs distinct GSM sample columns")
    return names[1:]


def author_url(accession, url):
    url = url.replace("ftp://", "https://", 1) if url.startswith("ftp://") else url
    bucket = "GSE" + accession[3:-3] + "nnn"
    root = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{bucket}/{accession}/suppl/"
    if url.startswith(root) and re.fullmatch(r"[\w.%-]+\.(csv|tsv|txt)(\.gz)?", url[len(root):], re.I):
        return url


def author_reader(name, first, remaining=()):
    extension = Path(name.lower().removesuffix(".gz")).suffix
    delimiter = {".csv": ",", ".tsv": "\t"}.get(extension)
    if delimiter is None:
        delimiter = "\t" if "\t" in first else " "
    return csv.reader(chain((first,), remaining), delimiter=delimiter, skipinitialspace=delimiter == " ")


def inspect_author_deposit(accession, url):
    source = author_url(accession, url)
    if source is None:
        return {"url": url, "status": "listed_only"}
    try:
        request = Request(source, headers={"User-Agent": "OrchestratedBio-GEO-Audit/1.0"})
        with urlopen(request, timeout=12) as response:
            stream = gzip.GzipFile(fileobj=response) if source.endswith(".gz") else response
            try:
                prefix = stream.readline(131073)
                first_data = stream.readline(131073)
            finally:
                if stream is not response:
                    stream.close()
        require(prefix and max(len(prefix), len(first_data)) <= 131072, "No readable table prefix within the inspection limit")
        rows = author_reader(source, prefix.decode("utf-8-sig", errors="replace"),
                             [first_data.decode("utf-8", errors="replace")])
        header = next(rows)
        first_row_columns = len(next(rows, []))
    except (OSError, EOFError, ValueError, csv.Error) as error:
        return {"url": source, "status": "inspection_failed", "detail": str(error)}
    return {"url": source, "status": "prefix_inspected",
            "prefix_sha256": hashlib.sha256(prefix + first_data).hexdigest(),
            "first_fields": header[:6], "header_columns": len(header), "first_row_columns": first_row_columns}


def author_sample_matches(header, records, key_fields, separator):
    lookup = defaultdict(list)
    for sample, fields in records.items():
        values = [fields.get(field, "") for field in key_fields] if key_fields else [sample]
        if all(values):
            lookup[separator.join(values)].append(sample)
    return [lookup.get(name, []) for name in header]


def scan_author_counts(raw, spec, records, destination=None):
    gene = spec.get("gene_id_column")
    symbol = spec.get("gene_symbol_column")
    keys = spec.get("sample_key", [])
    separator = spec.get("key_separator", "_")
    require(isinstance(gene, str) and (symbol is None or isinstance(symbol, str) and symbol and symbol != gene),
            "Name the gene ID column and, optionally, a distinct gene symbol column")
    require(isinstance(keys, list) and all(isinstance(key, str) and key for key in keys)
            and isinstance(separator, str), "Use exact GEO field names and a string sample-key separator")
    opener = gzip.open if raw.suffix.lower() == ".gz" else open
    seen, issues = {}, []
    issue_count = fractional_values = genes = 0
    excluded = spec.get("exclude_gene_ids", {})
    require(isinstance(excluded, dict) and all(gene_id.strip() and isinstance(reason, str) and reason.strip()
                                              for gene_id, reason in excluded.items()),
            "List each excluded gene ID with a reason")
    excluded_rows = {gene_id: [] for gene_id in excluded}
    sample_range = spec.get("sample_columns")

    def flag(message):
        nonlocal issue_count
        issue_count += 1
        if len(issues) < 25:
            issues.append(message)

    with opener(raw, "rt", encoding="utf-8-sig", newline="") as source:
        reader = author_reader(raw.name, source.readline(), source)
        header = next(reader, [])
        implicit_gene_id = spec.get("implicit_gene_id") is True
        implicit_row_names = spec.get("implicit_row_names") is True
        if implicit_gene_id or implicit_row_names:
            require(header and "" not in header, "An implicit leading column needs a nonempty header with no blank column")
            require(implicit_gene_id != implicit_row_names and (gene == "") == implicit_gene_id,
                    "Choose an implicit gene ID or unnamed row names with a separate named gene ID")
            header.insert(0, "")
        require(header.count(gene) == 1 and (symbol is None or header.count(symbol) == 1),
                f"Check the author matrix header and gene annotation columns. Header: {header[:25]}")
        id_column = header.index(gene)
        symbol_column = header.index(symbol) if symbol is not None else None
        non_sample_columns = {id_column, symbol_column, 0 if implicit_row_names else None}
        if sample_range is None:
            column_indices = [i for i in range(len(header)) if i not in non_sample_columns]
        else:
            require(isinstance(sample_range, list) and len(sample_range) == 2
                    and all(type(n) is int for n in sample_range) and 1 <= sample_range[0] <= sample_range[1] <= len(header),
                    "Give the first and last sample column numbers, starting at one")
            column_indices = range(sample_range[0] - 1, sample_range[1])
            require(not non_sample_columns.intersection(column_indices),
                    "The sample column range must exclude gene annotations and unnamed row names")
        matches = author_sample_matches([header[i] for i in column_indices], records, keys, separator)
        sample_join = [{"column": i + 1, "header": header[i], "matches": found}
                       for i, found in zip(column_indices, matches)]
        samples = []
        for entry in sample_join:
            found = entry["matches"]
            if len(found) != 1:
                flag(f"Column {entry['column']} {entry['header']!r} needs exactly one matching GEO sample. Found {found}")
            elif found[0] in samples:
                flag(f"Column {entry['column']} {entry['header']!r} repeats GEO sample {found[0]}")
            else:
                samples.append(found[0])
        if not column_indices:
            flag("The author matrix needs sample columns")
        target_context = (gzip.open(destination, "wt", encoding="utf-8", newline="")
                          if destination is not None and not issue_count else nullcontext())
        with target_context as target:
            writer = None if target is None else csv.writer(
                target, delimiter="\t", lineterminator="\n", quotechar=None, quoting=csv.QUOTE_NONE)
            if writer is not None:
                writer.writerow(["GeneID", *(["GeneSymbol"] if symbol is not None else []), *samples])
            for row in reader:
                line = reader.line_num
                if len(row) != len(header):
                    flag(f"Ragged author count row at line {line}")
                    continue
                gene_id = row[id_column].strip()
                cells = [row[i].strip() for i in column_indices]
                annotation = row[symbol_column].strip() if symbol_column is not None else ""
                if sample_range is not None and not gene_id and not annotation and not any(cells):
                    continue
                if gene_id in excluded_rows:
                    excluded_rows[gene_id].append(line)
                    continue
                if not gene_id:
                    flag(f"Empty gene ID at line {line}")
                    continue
                if gene_id in seen:
                    flag(f"Duplicate gene ID {gene_id!r} at lines {seen[gene_id]} and {line}")
                    continue
                seen[gene_id] = line
                annotations = [gene_id, *([annotation] if symbol is not None else [])]
                if any(re.search(r"[\t\r\n]", value) for value in annotations):
                    flag(f"Invalid gene annotation at line {line}")
                    continue
                try:
                    values = [float(value) for value in cells]
                except ValueError:
                    flag(f"Nonnumeric author count at line {line}")
                    continue
                if not all(math.isfinite(value) and value >= 0 for value in values):
                    flag(f"Counts must be finite and nonnegative at line {line}")
                    continue
                genes += 1
                fractional_values += sum(not value.is_integer() for value in values)
                if writer is not None:
                    writer.writerow([*annotations, *cells])
    if not genes:
        flag("The author file needs gene count rows")
    for gene_id, lines in excluded_rows.items():
        if not lines:
            flag(f"Excluded gene ID {gene_id!r} was not found in the deposited matrix")
    if fractional_values and spec["units"] != "estimated_counts":
        flag("The reviewed raw-count file contains fractional values. Check the quantification units")
    return {"header": header, "sample_join": sample_join, "sample_columns": samples, "genes": genes,
            "fractional_values": fractional_values, "excluded_rows": excluded_rows, "issue_count": issue_count, "issues": issues}


def convert_author_counts(raw, destination, spec, records):
    scan = scan_author_counts(raw, spec, records, destination)
    if scan["issue_count"]:
        raise ValueError(f"{scan['issues'][0]}. Run inspect-author for the column join and source rows.")
    return scan["sample_columns"], scan["genes"], scan["fractional_values"], scan["excluded_rows"]


def author_spec(study, plan):
    spec = plan.get("author_counts")
    require(plan.get("accession") == study["accession"] and plan.get("decision") == "fit"
            and isinstance(spec, dict), "Supply a fit plan with reviewed author_counts for this study")
    require(study["input_blocker"] in AUTHOR_FALLBACK, study["input_blocker"])
    require(spec.get("units") in ("raw_counts", "estimated_counts"),
            "Confirm raw_counts or estimated_counts from the study. TPM, FPKM and transformed data are unsupported.")
    url = author_url(study["accession"], string(spec, "url"))
    deposited = [author_url(study["accession"], item) for item in study["sources"].get("supplements", [])]
    require(url and url in deposited, "Use a supported count table listed in this series’ GEO supplements")
    return spec, url


def download_author_counts(work, spec, url):
    raw = work / ("deposited-" + url.rsplit("/", 1)[-1])
    download(url, raw)
    source_hash = digest(raw)
    if "sha256" in spec:
        require(spec["sha256"] == source_hash, "The deposited author file differs from its reviewed SHA-256")
    return raw, source_hash


def inspect_author(staged, plan_path):
    study = verified_study(staged)
    spec, url = author_spec(study, read_json(plan_path))
    with TemporaryDirectory(prefix=".inspect-author-", dir=staged) as temporary:
        raw, source_hash = download_author_counts(Path(temporary), spec, url)
        scan = scan_author_counts(raw, spec, study["sample_annotations"])
    return {"url": url, "source_sha256": source_hash, **scan,
            "samples_missing_from_ncbi": sorted(set(scan["sample_columns"]) - set(study["count_columns"]))}


def stage_author(staged, plan_path):
    study_path = staged / "study.json"
    study = verified_study(staged)
    spec, url = author_spec(study, read_json(plan_path))
    out = staged / "author-counts"
    require(not out.exists() and not (staged / "report").exists(), "Stage author counts in a fresh run directory")
    with TemporaryDirectory(prefix=".author-counts-", dir=staged) as temporary:
        work = Path(temporary) / "counts"
        work.mkdir()
        raw, source_hash = download_author_counts(work, spec, url)
        normalized = work / "matrix.tsv.gz"
        samples, genes, fractions, excluded_rows = convert_author_counts(raw, normalized, spec, study["sample_annotations"])
        write_json(work / "source.json", {"spec": spec, "url": url, "file": raw.name,
                  "source_sha256": source_hash, "matrix_sha256": digest(normalized),
                  "study_sha256": digest(study_path), "sample_columns": samples,
                  "genes": genes, "fractional_values": fractions, "excluded_rows": excluded_rows})
        work.rename(out)
    print(f"{out / 'source.json'} | {len(samples)} checked author count columns")


def stage(accession, question, matches, destination):
    accession = accession.upper()
    require(re.fullmatch(r"GSE\d+", accession), "Supply a GEO Series accession, for example GSE184752")
    locator = f"{GEO}/query/acc.cgi?acc={accession}"
    series_url = locator + "&targ=self&form=text&view=brief"
    samples_url = locator + "&targ=gsm&form=text&view=brief"
    require(not destination.exists(), f"Choose a fresh output directory: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".geo-", dir=destination.parent) as temporary:
        out = Path(temporary) / "evidence"
        out.mkdir()
        download(series_url, out / "series.soft")
        download(samples_url, out / "samples.soft")
        series = series_record(out / "series.soft", accession)
        records = sample_records(out / "samples.soft")
        species = {row.get("organism", "") for row in records.values()}
        build = BUILDS.get(next(iter(species))) if len(species) == 1 else None
        title = " ".join(series.get("title", []))
        assay = assay_review(series, records)
        sources = {
            "series": locator,
            "metadata": samples_url,
            "papers": [f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" for pmid in series.get("pubmed_id", [])
                       if pmid.isdecimal()],
            "supplements": [url for url in series.get("supplementary_file", []) if url != "NONE"],
        }
        candidates = [url for url in (author_url(accession, item) for item in sources["supplements"])
                      if url and "count" in url.rsplit("/", 1)[-1].casefold()]
        samples = []
        count_hash = None
        blocker = assay_blocker(assay, species)
        count_sources = {"ncbi": {"status": "not_applicable"}, "author": []}
        if not blocker:
            filename = f"{accession}_raw_counts_{build}_NCBI.tsv.gz"
            sources["counts"] = f"{GEO}/download/?type=rnaseq_counts&acc={accession}&format=file&file={filename}"
            ncbi = count_sources["ncbi"] = {"url": sources["counts"]}
            try:
                download(sources["counts"], out / "counts.tsv.gz")
                samples = matrix_samples(out / "counts.tsv.gz")
                require(set(samples) <= records.keys(), "Count columns lack matching GEO sample records")
                count_hash = digest(out / "counts.tsv.gz")
                ncbi.update(status="verified", columns=len(samples), sha256=count_hash)
            except (OSError, EOFError, ValueError) as error:
                absent = isinstance(error, HTTPError) and error.code in (404, 410)
                blocker = NO_NCBI_COUNTS if absent else UNCHECKED_NCBI_COUNTS
                ncbi.update(status="absent" if absent else "inspection_failed", detail=str(error))
                (out / "counts.tsv.gz").unlink(missing_ok=True)
                samples = []
            count_sources["author"] = [inspect_author_deposit(accession, url) for url in sources["supplements"]]
        source_files = ["series.soft", "samples.soft"]
        if blocker in AUTHOR_FALLBACK:
            organism = next(iter(species)).replace(" ", "_")
            url = f"{GENE_INFO}/{organism}.gene_info.gz"
            try:
                download(url, out / "gene-info.gz")
            except (URLError, TimeoutError) as error:
                (out / "gene-info.gz").unlink(missing_ok=True)
                print(f"Gene symbol lookup unavailable: {error}")
            else:
                sources["gene_annotation"] = url
                source_files.append("gene-info.gz")
        write_json(out / "study.json", {
            "accession": accession, "title": title, "question": question, "same_within_pair": matches,
            "summary": series.get("summary", []), "overall_design": series.get("overall_design", []),
            "organisms": sorted(species), "assay_review": assay, "sources": sources, "sample_annotations": records,
            "count_columns": samples, "counts_sha256": count_hash, "input_blocker": blocker,
            "author_count_candidates": candidates, "count_sources": count_sources,
            "source_sha256": {name: digest(out / name) for name in source_files},
        })
        out.rename(destination)
    print(f"{destination / 'study.json'} | {len(samples)} count columns")
    if blocker:
        print(blocker)


def apply_annotations(records, table):
    with table.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        names = reader.fieldnames or []
        require({"sample", "source"} <= set(names) and len(names) > 2 and len(names) == len(set(names)),
                "Annotation TSV needs sample, source and distinct annotation columns")
        existing = set().union(*(row.keys() for row in records.values()))
        added = [name for name in names if name not in ("sample", "source")]
        require(all(added) and not (set(added) & existing), "Use new names for reviewed annotation fields")
        seen = {}
        for row in reader:
            sample, source = row["sample"], row["source"]
            require(None not in row and None not in row.values(), f"Ragged annotation row for {sample}")
            require(sample in records and sample not in seen, f"Unknown or duplicate annotated sample: {sample}")
            require(source.startswith("https://"), f"Provide a public source URL for {sample}")
            seen[sample] = source
            records[sample].update({name: row[name] for name in added})
    require(seen, "The annotation TSV needs at least one sample")
    return seen


def verified_study(staged):
    study = read_json(staged / "study.json")
    hashes = study["source_sha256"]
    require({"series.soft", "samples.soft"} <= hashes.keys()
            <= {"series.soft", "samples.soft", ANNOTATIONS, "gene-info.gz"},
            "The staged study has an incomplete or unexpected source inventory")
    for name, checksum in hashes.items():
        require(digest(staged / name) == checksum, f"Staged source changed: {name}")
    series = series_record(staged / "series.soft", study["accession"])
    records = sample_records(staged / "samples.soft")
    assay = assay_review(series, records)
    if "assay_review" in study:
        require(study["assay_review"] == assay, "The staged assay review differs from GEO. Prepare the study again.")
    blocker = assay_blocker(assay, {row.get("organism", "") for row in records.values()})
    if blocker:
        study.update(input_blocker=blocker, assay_review=assay)
    sources = apply_annotations(records, staged / ANNOTATIONS) if ANNOTATIONS in hashes else {}
    require(records == study["sample_annotations"] and sources == study.get("annotation_sources", {})
            and sorted(set(sources.values())) == study["sources"].get("reviewed_annotations", []),
            "Staged sample labels or source links differ from GEO and the reviewed crosswalk. Prepare the study again.")
    require(("gene-info.gz" in hashes) == ("gene_annotation" in study["sources"]),
            "The staged gene annotation does not match its source inventory")
    if study["counts_sha256"] is not None:
        counts = staged / "counts.tsv.gz"
        require(digest(counts) == study["counts_sha256"], "Staged count file changed; prepare the study again")
        ncbi = study.get("count_sources", {}).get("ncbi", {})
        fixture = study.get("count_fixture")
        if fixture is not None:
            require(isinstance(fixture, dict) and set(fixture) == {"parent_sha256", "description"}
                    and re.fullmatch(r"[0-9a-f]{64}", string(fixture, "parent_sha256"))
                    and fixture["parent_sha256"] == ncbi.get("sha256")
                    and fixture["parent_sha256"] != study["counts_sha256"],
                    "A synthetic count fixture must record the original NCBI matrix hash and a distinct test matrix")
            string(fixture, "description")
        elif ncbi.get("sha256"):
            require(study["counts_sha256"] == ncbi["sha256"],
                    "The staged count file differs from the recorded NCBI matrix. Prepare the study again.")
        require(matrix_samples(counts) == study["count_columns"] and set(study["count_columns"]) <= records.keys(),
                "Staged NCBI count columns differ from the verified count matrix")
    else:
        require(not study["count_columns"], "Staged NCBI count columns have no verified count matrix")
        require("count_fixture" not in study, "A synthetic count fixture needs a staged count matrix")
    return study


def write_annotations(staged, study, table):
    saved = staged / ANNOTATIONS
    sources = apply_annotations(study["sample_annotations"], table)
    study["annotation_sources"] = sources
    study["sources"]["reviewed_annotations"] = sorted(set(sources.values()))
    shutil.copyfile(table, saved)
    study["source_sha256"][saved.name] = digest(saved)
    write_json(staged / "study.json", study)


def annotate(staged, table, destination=None):
    study = verified_study(staged)
    if destination is None:
        require(not (staged / ANNOTATIONS).exists() and not (staged / "report").exists(),
                "Use annotate --out with a new run directory to revise reviewed annotations")
        write_annotations(staged, study, table)
        return

    require(not destination.exists(), f"Choose a fresh output directory: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    study["sample_annotations"] = sample_records(staged / "samples.soft")
    study["source_sha256"].pop(ANNOTATIONS, None)
    names = list(study["source_sha256"])
    if study["counts_sha256"] is not None:
        names.append("counts.tsv.gz")
    with TemporaryDirectory(prefix=".annotations-", dir=destination.parent) as temporary:
        revised = Path(temporary) / "run"
        revised.mkdir()
        for name in names:
            shutil.copyfile(staged / name, revised / name)
        write_annotations(revised, study, table)
        revised.rename(destination)
    print(f"Revised study | {destination / 'study.json'}")


def string(plan, field):
    value = plan.get(field)
    require(isinstance(value, str) and value.strip(), f"Plan requires {field}")
    return value.strip()


def source_review(study, plan, count_hashes=()):
    review = plan.get("source_review")
    if review is None:
        return []
    require(isinstance(review, dict) and re.fullmatch(r"[0-9a-f]{64}", string(review, "counts_sha256")),
            "Source review requires the reviewed count file's SHA-256")
    require(review["counts_sha256"] in (study["counts_sha256"], *count_hashes),
            "The source review SHA-256 does not match a staged count file.")
    notes = review.get("notes")
    require(isinstance(notes, list) and all(isinstance(note, dict) for note in notes),
            "Source review notes must be a list of objects")
    related = study["sources"].get("papers", []) + study["sources"].get("supplements", [])
    related = {url.replace("ftp://", "https://", 1) if url.startswith("ftp://") else url for url in related}
    for note in notes:
        require(string(note, "url").startswith("https://") and note["url"] in related,
                "Each source review note must point to a paper or supplement in the staged GEO record")
        string(note, "label")
        string(note, "text")
    return notes


def sequencing_review(plan):
    if "sequencing_qc" not in plan:
        return []
    checks = plan["sequencing_qc"]
    require(isinstance(checks, dict) and checks.keys() <= QC_CHECKS.keys(), "Use the documented sequencing_qc fields.")
    review = []
    for key, label in QC_CHECKS.items():
        if key not in checks:
            continue
        row = checks[key]
        require(isinstance(row, dict) and row.get("status") in ("reported", "unavailable"),
                f"{key} needs a reported or unavailable status.")
        item = {"check": label, "status": row["status"], "finding": string(row, "finding")}
        if row["status"] == "reported":
            url = string(row, "source")
            require(re.fullmatch(r"https://[A-Za-z0-9.-]+(?::\d+)?(?:[/?#][^\s<>()]*)?", url),
                    f"{key} needs a public HTTPS source.")
            item["source"] = url
        review.append(item)
    return review


def publication_review(plan):
    if "publication_review" not in plan:
        return []
    checks = plan["publication_review"]
    fields = {**PUBLICATION_CHECKS, "comparison": "Published comparison"}
    require(isinstance(checks, dict) and PUBLICATION_CHECKS.keys() <= checks.keys() <= fields.keys(),
            "Publication review needs paper, methods, tables, supplements and metadata.")
    review = []
    for key, label in fields.items():
        if key not in checks:
            continue
        row = checks[key]
        positive = "found" if key == "metadata" else "checked"
        incomplete = "unverified" if key == "metadata" else "unavailable"
        require(isinstance(row, dict) and row.get("status") in (positive, "not_found", incomplete),
                f"Publication review {key} needs a {positive}, not_found or {incomplete} status.")
        item = {"check": label, "status": row["status"].replace("_", " ").capitalize(),
                "finding": string(row, "finding")}
        if row["status"] == positive or "source" in row:
            url = string(row, "source")
            require(re.fullmatch(r"https://[A-Za-z0-9.-]+(?::\d+)?(?:[/?#][^\s<>()]*)?", url),
                    f"Publication review {key} needs a public HTTPS source.")
            item["source"] = url
        review.append(item)
    return review


def check_proposed_pairs(plan, checked, annotations):
    proposed = plan.get("proposed_pairs")
    if proposed is None:
        return {}
    require(isinstance(proposed, list) and all(isinstance(pair, list) and len(pair) == 2
            and all(isinstance(sample, str) and re.fullmatch(r"GSM\d+", sample) for sample in pair)
            for pair in proposed), "Each proposed pair needs [denominator GSM, numerator GSM]")
    proposed_set = {tuple(pair) for pair in proposed}
    require(len(proposed_set) == len(proposed), "Proposed pairs contain duplicate rows")
    expected = {(pair["denominator"], pair["numerator"]) for pair in checked}
    mismatches = []
    for wrong in sorted(proposed_set - expected):
        observed = [annotations.get(sample, {}) for sample in wrong]
        mismatches.append({"samples": wrong, "observed_units": [row.get(plan["unit_field"]) for row in observed],
                           "observed_conditions": [row.get(plan["condition_field"]) for row in observed]})
    return {"unexpected": mismatches, "omitted": sorted(expected - proposed_set)}


def pair_conflict_reason(check, comparison):
    expected = (comparison["denominator"], comparison["numerator"])
    details = []
    for row in check["unexpected"][:3]:
        samples = row["samples"]
        observed = row["observed_conditions"]
        if tuple(observed) == expected[::-1] and row["observed_units"][0] == row["observed_units"][1]:
            details.append(f"Reversed visit order: {samples[1]} is {observed[1]} and "
                           f"{samples[0]} is {observed[0]}.")
        else:
            visits = [label or "unverified visit" for label in observed]
            details.append(f"Proposed pair {samples[0]} ({visits[0]}) and "
                           f"{samples[1]} ({visits[1]}) failed the donor or visit check.")
    if not details:
        for left, right in check["omitted"][:3]:
            details.append(f"Missing verified pair: {left} ({expected[0]}) and {right} ({expected[1]}).")
    return (" ".join(details) + " Use the verified pairs in the audit and review the plan again.").strip()


def matrix_rank(rows):
    matrix = [[Fraction(value) for value in row] for row in rows]
    rank = 0
    cols = len(matrix[0]) if matrix else 0
    for col in range(cols):
        pivot = next((row for row in range(rank, len(matrix)) if matrix[row][col] != 0), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][col]
        matrix[rank] = [value / scale for value in matrix[rank]]
        for row in range(rank + 1, len(matrix)):
            factor = matrix[row][col]
            if factor != 0:
                matrix[row] = [matrix[row][c] - factor * matrix[rank][c] for c in range(cols)]
        rank += 1
    return rank


def nuisance_identifiability(ready, fields):
    pairs = list(zip(ready[::2], ready[1::2]))
    levels = {field: sorted({row["annotations"][field] for row in ready}) for field in fields}
    columns = [(field, level) for field in fields for level in levels[field][1:]]
    nuisance_rows = [
        [int(right["annotations"][field] == level) - int(left["annotations"][field] == level)
         for field, level in columns]
        for left, right in pairs
    ]
    nuisance_rank = matrix_rank(nuisance_rows)
    full_within_rank = matrix_rank([row + [1] for row in nuisance_rows])
    estimable = full_within_rank > nuisance_rank
    pair_count = len(pairs)
    return {
        "estimable": estimable,
        "confounded": not estimable,
        "pairs": pair_count,
        "nuisance_rank": nuisance_rank,
        "design_rank": pair_count + full_within_rank,
        "residual_df": pair_count - full_within_rank if estimable else None,
    }


def compile_cohort(study, plan, count_hashes=(), *, minimum_pairs=3, cohort_only=False):
    accession = study["accession"]
    decision = string(plan, "decision")
    require(decision in ("fit", "hold"), "Decision must be fit or hold")
    require(plan.get("accession") == accession, "The plan must name the staged GEO accession")
    base = {"accession": accession, "title": study["title"], "question": study["question"],
            "sources": study["sources"], "source_sha256": study["source_sha256"],
            "counts_sha256": study["counts_sha256"], "comparison": None, "samples": [],
            "records_in_geo": len(study["sample_annotations"]), "count_columns": len(study["count_columns"]),
            "source_review": source_review(study, plan, count_hashes)}
    if "count_fixture" in study:
        require("author_counts" not in plan, "Use a synthetic count fixture with the staged NCBI contrast")
        base["count_fixture"] = study["count_fixture"]
    if "assay_review" in study:
        base["assay_review"] = study["assay_review"]
    if "count_sources" in study:
        base["count_sources"] = study["count_sources"]
    quality = sequencing_review(plan)
    if quality:
        base["sequencing_qc"] = quality
    publication = publication_review(plan)
    if publication:
        base["publication_review"] = publication

    if decision == "hold" and plan.get("hold_kind") == "missing_counts" and study["input_blocker"] in AUTHOR_FALLBACK:
        require("count_sources" in study, "Prepare the study again to check both count sources.")
        if study["count_columns"]:
            trial = {**plan, "decision": "fit"}
            trial.pop("proposed_pairs", None)
            require(compile_cohort(study, trial, count_hashes, minimum_pairs=minimum_pairs)["decision"] == "hold",
                    "The checked NCBI matrix supports this contrast. Review a fit plan before holding for missing counts.")
        return {**base, "decision": "hold", "reason": string(plan, "reason")}
    if study["input_blocker"]:
        return {**base, "decision": "hold", "reason": study["input_blocker"]}
    if decision == "hold":
        return {**base, "decision": "hold", "reason": string(plan, "reason")}

    annotations = study["sample_annotations"]
    count_columns = set(study["count_columns"])
    unit_field, condition_field = string(plan, "unit_field"), string(plan, "condition_field")
    numerator, denominator = string(plan, "numerator"), string(plan, "denominator")
    require(unit_field != condition_field and numerator != denominator, "Pairing and contrast fields must differ")
    filters = plan.get("filters", {})
    require(isinstance(filters, dict) and all(isinstance(v, str) and v for v in filters.values()),
            "Filters must map fields to exact values")
    matches = plan.get("same_within_pair", [])
    nuisance = plan.get("nuisance_fields", [])
    require(all(isinstance(fields, list) and all(isinstance(field, str) for field in fields)
                for fields in (matches, nuisance)), "Matching and nuisance fields must be lists of field names")
    matches = sorted(set(matches + study["same_within_pair"]))
    nuisance = sorted(set(nuisance))
    known_fields = set().union(*(row.keys() for row in annotations.values()))
    require({unit_field, condition_field, *filters, *matches, *nuisance} <= known_fields,
            "Use exact field names from study.json")
    require(condition_field not in nuisance, "The condition cannot also be a nuisance field")
    categories = {numerator: "numerator", denominator: "denominator"}
    base["comparison"] = {"numerator": numerator, "denominator": denominator, "unit_field": unit_field,
                          "condition_field": condition_field, "filters": filters,
                          "same_within_pair": matches, "nuisance_fields": nuisance,
                          "model": "~ unit + group", "minimum_pairs": minimum_pairs, "min_total_count": 10}
    if "display_labels" in plan:
        labels = plan["display_labels"]
        require(isinstance(labels, dict) and labels.keys() == {"numerator", "denominator"},
                "display_labels must contain exactly numerator and denominator")
        display = {role: string(labels, role) for role in ("denominator", "numerator")}
        require(display["denominator"] != display["numerator"], "Display labels must differ")
        base["comparison"]["display_labels"] = display
    eligible = defaultdict(dict)
    blockers = []

    for sample, fields in annotations.items():
        unit = fields.get(unit_field, "")
        label = fields.get(condition_field, "")
        role = categories.get(label, "")
        row = {"sample": sample, "unit": unit, "label": label, "group": role,
               "annotations": {field: fields.get(field, "") for field in matches + nuisance},
               "source": study.get("annotation_sources", {}).get(sample, f"{GEO}/query/acc.cgi?acc={sample}"),
               "disposition": ""}
        base["samples"].append(row)
        if sample not in count_columns:
            row["disposition"] = "no count column"
        elif label and not role:
            row["disposition"] = "outside comparison"
        elif any(fields.get(field) and fields[field] != value for field, value in filters.items()):
            row["disposition"] = "outside population filter"
        elif not all(fields.get(field) for field in (unit_field, condition_field, *filters, *matches, *nuisance)):
            row["disposition"] = "unresolved study annotation"
            blockers.append(f"{sample} lacks a required annotation")
        elif role in eligible[unit]:
            row["disposition"] = "ambiguous replicate"
            blockers.append(f"Multiple {label} samples for {unit}")
        else:
            eligible[unit][role] = row

    ready = []
    for unit, pair in eligible.items():
        if set(pair) != {"denominator", "numerator"}:
            next(iter(pair.values()))["disposition"] = "no eligible mate"
            continue
        left, right = pair["denominator"], pair["numerator"]
        differences = [field for field in matches if left["annotations"][field] != right["annotations"][field]]
        if differences:
            left["disposition"] = right["disposition"] = "differs within pair: " + ", ".join(differences)
        else:
            ready.extend((left, right))

    if len(ready) < 2 * minimum_pairs:
        detail = " Required within-pair matches: " + ", ".join(matches) + "." if matches else ""
        required = "three" if minimum_pairs == 3 else str(minimum_pairs)
        blockers.append(f"Only {len(ready) // 2} complete pairs remain. The workflow requires at least {required}." + detail)
    changes = {}
    for field in nuisance:
        changed = [left["unit"] for left, right in zip(ready[::2], ready[1::2])
                   if left["annotations"][field] != right["annotations"][field]]
        if changed:
            changes[field] = changed
    base["comparison"]["nuisance_changes"] = changes
    if ready and changes:
        identifiability = nuisance_identifiability(ready, sorted(changes))
        base["comparison"]["nuisance_identifiability"] = identifiability
        if identifiability["confounded"]:
            joined = ", ".join(sorted(changes))
            blockers.append(
                f"Declared nuisance fields ({joined}) are completely confounded with condition across the "
                f"{len(ready) // 2} eligible pairs; no additive paired model can separate them."
            )
        elif not cohort_only:
            for field, changed in changes.items():
                blockers.append(
                    f"{field} changes within {len(changed)} of {len(ready) // 2} eligible pairs. "
                    "The bundled unadjusted paired model cannot adjust for this change; use review-pairs "
                    "with a batch-adjusted model if residual degrees of freedom and QC support it."
                )
    checked = [{"unit": left["unit"], "denominator": left["sample"], "numerator": right["sample"],
                "denominator_condition": left["label"], "numerator_condition": right["label"]}
               for left, right in zip(ready[::2], ready[1::2])]
    base["verified_pairs"] = checked
    pair_check = check_proposed_pairs(plan, checked, annotations)
    if pair_check:
        base["proposed_pair_check"] = pair_check
        if pair_check["unexpected"] or pair_check["omitted"]:
            blockers.append(pair_conflict_reason(pair_check, base["comparison"]))

    for row in ready:
        row["disposition"] = "eligible; fit withheld" if blockers else "included"
    if blockers:
        for row in base["samples"]:
            if not row["disposition"]:
                row["disposition"] = "unresolved cohort"
        return {**base, "decision": "hold", "reason": "; ".join(dict.fromkeys(blockers))}
    base["comparison"]["pairs"] = len(ready) // 2
    return {**base, "decision": "fit", "reason": "", "included": [row["sample"] for row in ready]}


def export_reviewed_pairs(matrix, samples, plan_path, output):
    """Build one ordered cohort for an external method from audited sample labels."""
    plan = read_json(plan_path)
    accession = string(plan, "accession")
    require(plan.get("decision") == "fit", "Supply the intended comparison as a fit plan.")
    require(not plan.get("author_counts"), "Supply the staged expression matrix directly.")
    require(not output.exists(), "Choose a new output directory for the reviewed cohort.")
    source_hashes = {"matrix": digest(matrix), "samples": digest(samples), "plan": digest(plan_path)}
    annotations, sources, columns_by_sample = {}, {}, {}
    mapped_columns = set()
    with samples.open(encoding="utf-8-sig", newline="") as handle:
        table = csv.DictReader(handle, delimiter="\t")
        fields = table.fieldnames or []
        required = {"matrix_column", "sample", "source", "source_label"}
        require(required <= set(fields) and len(set(fields)) == len(fields), "Invalid reviewed sample table header.")
        for row in table:
            require(None not in row and None not in row.values(), "Ragged row in reviewed sample table.")
            column, sample, source = (row.pop(key).strip() for key in ("matrix_column", "sample", "source"))
            require(column and column not in mapped_columns, f"Duplicate or empty matrix column: {column}")
            require(re.fullmatch(r"GSM\d+", sample) and sample not in annotations, f"Invalid or repeated sample: {sample}")
            require(source.startswith("https://") and row["source_label"].strip(), f"Missing source evidence for {sample}")
            annotations[sample] = {key: value.strip() for key, value in row.items()}
            sources[sample] = source
            columns_by_sample[sample] = column
            mapped_columns.add(column)
    require(annotations, "The reviewed sample table is empty.")
    opener = gzip.open if matrix.suffix == ".gz" else open
    output.parent.mkdir(parents=True, exist_ok=True)
    with opener(matrix, "rt", encoding="utf-8-sig", newline="") as handle, TemporaryDirectory(
            prefix=".cohort-", dir=output.parent) as temporary:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, [])
        require(len(header) >= 2 and all(header) and len(set(header)) == len(header),
                "The matrix needs a feature column and unique, nonempty sample headers.")
        observed = set(header[1:])
        study = {"accession": accession, "title": plan.get("title", accession), "question": plan.get("question", ""),
                 "sources": {}, "source_sha256": source_hashes, "counts_sha256": source_hashes["matrix"],
                 "sample_annotations": annotations, "annotation_sources": sources, "input_blocker": "",
                 "count_columns": [sample for sample, column in columns_by_sample.items() if column in observed],
                 "same_within_pair": []}
        audit = compile_cohort(study, plan, minimum_pairs=2, cohort_only=True)
        audit["scope"] = "cohort_only"
        audit["unmapped_matrix_columns"] = [column for column in header[1:] if column not in mapped_columns]
        # The export checks the cohort. The external runner still reviews the design and method.
        del audit["comparison"]["model"]
        del audit["comparison"]["min_total_count"]
        for row in audit["samples"]:
            row["matrix_column"] = columns_by_sample[row["sample"]]
            row["source_label"] = annotations[row["sample"]]["source_label"]
        staged = Path(temporary) / "review"
        staged.mkdir()
        with (staged / "pairs.tsv").open("w", encoding="utf-8", newline="") as pairs:
            writer = csv.writer(pairs, delimiter="\t", lineterminator="\n")
            writer.writerow(["unit", "reference_sample", "target_sample", "reference_column", "target_column"])
            for pair in audit["verified_pairs"]:
                left, right = pair["denominator"], pair["numerator"]
                writer.writerow([pair["unit"], left, right, columns_by_sample[left], columns_by_sample[right]])
        if audit["decision"] == "fit":
            included = audit["included"]
            indices = [header.index(columns_by_sample[sample]) for sample in included]
            comparison = audit["comparison"]
            fit_fields = {
                *required, comparison["unit_field"], comparison["condition_field"],
                *comparison["filters"], *comparison["same_within_pair"], *comparison["nuisance_fields"],
            }
            with (staged / "samples.tsv").open("w", encoding="utf-8", newline="") as selected:
                writer = csv.DictWriter(selected, [field for field in fields if field in fit_fields],
                                        delimiter="\t", lineterminator="\n", extrasaction="ignore")
                writer.writeheader()
                for sample in included:
                    writer.writerow({**annotations[sample], "matrix_column": columns_by_sample[sample],
                                     "sample": sample, "source": sources[sample]})
            with (staged / "matrix.tsv").open("w", encoding="utf-8", newline="") as selected:
                writer = csv.writer(selected, delimiter="\t", lineterminator="\n")
                writer.writerow([header[0], *(header[i] for i in indices)])
                for row in reader:
                    require(len(row) == len(header), "Ragged row in expression matrix.")
                    writer.writerow([row[0], *(row[i] for i in indices)])
            audit["selected_matrix_sha256"] = digest(staged / "matrix.tsv")
            audit["selected_samples_sha256"] = digest(staged / "samples.tsv")
        require({"matrix": digest(matrix), "samples": digest(samples), "plan": digest(plan_path)} == source_hashes,
                "An input changed during cohort review.")
        write_json(staged / "cohort.json", audit)
        staged.rename(output)
    return audit


def author_cohort(staged, study, plan, reference):
    directory = staged / "author-counts"
    source_path = directory / "source.json"
    require(source_path.is_file(), "Run stage-author with the reviewed plan before fitting author counts")
    source = read_json(source_path)
    require(source["spec"] == plan["author_counts"] and source["study_sha256"] == digest(staged / "study.json"),
            "The reviewed count specification or study record changed. Stage author counts again in a fresh run.")
    matrix = directory / "matrix.tsv.gz"
    deposited_name = "deposited-" + source["url"].rsplit("/", 1)[-1]
    require(digest(matrix) == source["matrix_sha256"]
            and digest(directory / deposited_name) == source["source_sha256"], "Staged author counts changed")
    active_study = {**study, "count_columns": source["sample_columns"], "counts_sha256": source["matrix_sha256"],
                    "input_blocker": "" if study["input_blocker"] == NO_NCBI_COUNTS else study["input_blocker"]}
    cohort = compile_cohort(active_study, plan, (source["source_sha256"], study["counts_sha256"]))
    if cohort["source_review"] and plan["source_review"]["counts_sha256"] == study["counts_sha256"]:
        cohort["source_review"] = [{**note, "label": f"NCBI reference · {note['label']}"}
                                   for note in cohort["source_review"]]
    cohort["count_input"] = {**source, "method": "edgeR", "ncbi_columns": len(study["count_columns"])}
    if reference["decision"] == cohort["decision"] == "fit":
        previous, expanded = reference["included"], cohort["included"]
        previous_pairs = set(zip(previous[::2], previous[1::2]))
        expanded_pairs = set(zip(expanded[::2], expanded[1::2]))
        if previous_pairs < expanded_pairs:
            tracked = plan.get("pair_addition_genes", [])
            require(isinstance(tracked, list) and len(tracked) <= 12
                    and all(isinstance(gene, str) and gene for gene in tracked)
                    and len(tracked) == len(set(tracked)), "Use up to 12 distinct gene IDs for the pair-addition plot")
            added = [sample for sample in expanded if sample not in previous]
            cohort["included"] = previous + added
            cohort["pair_addition"] = {"reference_samples": previous, "reference_pairs": len(previous_pairs),
                                       "added_samples": added,
                                       "missing_from_ncbi": [sample for sample in added if sample not in study["count_columns"]],
                                       "tracked_genes": tracked}
    return matrix, cohort


def resolve_method(plan, source):
    requested = plan.get("method_choice", {})
    require(isinstance(requested, dict)
            and ("method_choice" not in plan or set(requested) == {"primary", "reason"}),
            "method_choice needs primary and reason")
    default = "edgeR" if source else "DESeq2"
    primary = string(requested, "primary") if requested else default
    require(primary in ("DESeq2", "edgeR"), "Choose DESeq2 or edgeR as the primary method")
    fractional = bool(source and source["fractional_values"])
    require(not fractional or primary == "edgeR", "Fractional estimated counts require edgeR in this workflow")
    if requested:
        reason = string(requested, "reason")
    elif fractional:
        reason = "edgeR accepts the documented fractional count estimates without rounding."
    elif source:
        reason = "The workflow defaults to edgeR for reviewed author counts."
    else:
        reason = "The workflow defaults to DESeq2 for NCBI integer counts."
    sensitivity = [] if fractional else [
        method for method in ("DESeq2", "edgeR", "limma-voom") if method != primary
    ]
    return {"primary": primary, "reason": reason, "sensitivity": sensitivity,
            "fractional_counts": fractional}


def resolve_cohort(staged, plan_path):
    study = verified_study(staged)
    plan_bytes = plan_path.read_bytes()
    plan = json.loads(plan_bytes)
    counts = staged / "counts.tsv.gz"
    if (plan.get("decision") == "fit" and "author_counts" in plan
            and study["input_blocker"] in AUTHOR_FALLBACK):
        reference = compile_cohort(study, {key: value for key, value in plan.items()
                                           if key not in ("source_review", "proposed_pairs")})
        counts, cohort = author_cohort(staged, study, plan, reference)
    else:
        cohort = compile_cohort(study, plan)
    if cohort["decision"] == "fit":
        source = cohort.get("count_input")
        choice = resolve_method(plan, source)
        cohort["method_choice"] = choice
        if source:
            source["method"] = choice["primary"]
    cohort["study_sha256"] = digest(staged / "study.json")
    cohort["plan_sha256"] = hashlib.sha256(plan_bytes).hexdigest()
    cohort["author_count_candidates"] = study.get("author_count_candidates", [])
    cohort["review_id"] = hashlib.sha256(json.dumps(cohort, sort_keys=True).encode()).hexdigest()
    return counts, cohort, plan_bytes


def review_markdown(cohort):
    def cell(value):
        return escape(" ".join(str(value).split())).replace("|", "&#124;")

    comparison = cohort["comparison"]
    lines = [f"## {cohort['accession']} · {cohort['decision'].capitalize()}", ""]
    if cohort["question"]:
        lines.extend([f"**Question** · {cell(cohort['question'])}", ""])
    if comparison:
        labels = comparison.get("display_labels", comparison)
        lines.extend([f"**Comparison** · {cell(labels['numerator'])} minus {cell(labels['denominator'])}", ""])
    if cohort["decision"] == "fit":
        source = cohort.get("count_input")
        fixture = cohort.get("count_fixture")
        label = "Synthetic test matrix" if fixture else "Author counts" if source else "NCBI-generated counts"
        url = None if fixture else source["url"] if source else cohort["sources"].get("counts")
        lines.extend([f"**Count source** · [{label}]({url})" if url else f"**Count source** · {label}", ""])
        choice = cohort["method_choice"]
        lines.extend([f"**Primary method** · {choice['primary']}. {cell(choice['reason'])}", ""])
        sensitivity = ", ".join(choice["sensitivity"]) or "None for fractional estimates in this workflow"
        lines.extend([f"**Method sensitivity fits** · {sensitivity}", ""])
        pairs = cohort["verified_pairs"]
        lines.extend([f"**Verified pairs** · {len(pairs)}", "",
                      "| Donor | Denominator | Numerator |",
                      "| --- | --- | --- |"])
        for pair in pairs:
            left = f"{pair['denominator']} ({cell(pair['denominator_condition'])})"
            right = f"{pair['numerator']} ({cell(pair['numerator_condition'])})"
            lines.append(f"| {cell(pair['unit'])} | {left} | {right} |")
    else:
        lines.append(f"**Why the fit is on hold** · {cell(cohort['reason'])}")
    if cohort.get("count_fixture"):
        lines.extend(["", f"**Synthetic input** · {cell(cohort['count_fixture']['description'])}"])
    excluded = Counter(row["disposition"] for row in cohort["samples"]
                       if row["disposition"] not in ("included", "eligible; fit withheld"))
    if excluded:
        lines.extend(["", "### Samples outside the fit", ""])
        lines.extend(f"- {cell(reason)} · {number}" for reason, number in sorted(excluded.items()))
    for key, heading, missing in (
        ("publication_review", "Publication and metadata check", "Publication review was not recorded."),
        ("sequencing_qc", "Sequencing quality", "Sequencing QC was not recorded."),
    ):
        lines.extend(["", f"### {heading}", ""])
        checks = cohort.get(key, [])
        for row in checks:
            source = f" [Source](<{row['source']}>)" if "source" in row else ""
            lines.append(f"- **{row['check']} · {row['status']}.** {cell(row['finding'])}{source}")
        if not checks:
            lines.append(missing)
    lines.extend(["", f"Review ID `{cohort['review_id']}`"])
    return "\n".join(lines) + "\n"


def runtime():
    quarto = shutil.which("quarto")
    rscript = shutil.which("Rscript")
    require(quarto and rscript, "Install Quarto and R, then use the setup instructions in README.md")
    version = subprocess.check_output([quarto, "--version"], text=True).strip()
    require(version == QUARTO_VERSION, f"Expected Quarto {QUARTO_VERSION}, got {version}")
    inherited = ("PATH", "HOME", "USERPROFILE", "SystemRoot", "SYSTEMROOT", "WINDIR",
                 "TEMP", "TMP", "TMPDIR", "LANG", "LC_ALL")
    env = {key: os.environ[key] for key in inherited if key in os.environ}
    env["GEO_R_LIBRARY"] = str(ROOT / ".r-library")
    env["GEO_R_LOCK"] = str(ROOT / "renv.lock")
    env["R_LIBS_USER"] = env["R_LIBS_SITE"] = env["GEO_R_LIBRARY"]
    env["QUARTO_R"] = str(Path(rscript).parent)
    env["R_PROFILE_USER"] = os.devnull
    env["R_ENVIRON_USER"] = os.devnull
    env["OMP_NUM_THREADS"] = env["OPENBLAS_NUM_THREADS"] = "1"
    return rscript, quarto, env


def runtime_record(rscript, env):
    probe = """
      info <- sessionInfo()
      cat(jsonlite::toJSON(list(r = paste(info$R.version$major, info$R.version$minor, sep="."),
          platform = info$R.version$platform, os = info$running, locale = info$locale,
          blas = info$BLAS, lapack = info$LAPACK, lapack_version = info$LA_version),
          auto_unbox = TRUE, null = "null"))
    """
    record = json.loads(subprocess.check_output([rscript, "--vanilla", "-e", probe], env=env, text=True))
    for key in ("blas", "lapack"):
        location = record.get(key)
        if isinstance(location, str) and Path(location).is_file():
            record[f"{key}_sha256"] = digest(Path(location))
    return record


def record_refit_event(output, attempt, unit, runtime_sha, status, **details):
    event = {"attempt": attempt, "omitted_unit": unit, "runtime_sha256": runtime_sha,
             "status": status, "at": datetime.now(timezone.utc).isoformat(), **details}
    with (output / "refit-attempts.jsonl").open("a", encoding="utf-8", newline="\n") as log:
        log.write(json.dumps(event, ensure_ascii=False) + "\n")
        log.flush()
        os.fsync(log.fileno())


def render_report(work, quarto, env, slides=False):
    audit_files = ("plan.json", "cohort.json", "summary.json", "checks.tsv", "samples.tsv", "sample-qc.tsv",
                   "pair-qc.tsv", "qc-sheet.png",
                   "pca.tsv", "pca-pairs.tsv", "results.tsv", "candidates.tsv", "heatmap.tsv",
                   "heatmap-labels.tsv", "pair-effects.tsv", "pair-sensitivity.tsv", "refit-status.tsv",
                   "pair-addition.tsv", "pair-addition-samples.tsv", "pair-addition-expression.tsv",
                   "method-comparison.tsv", "method-results.tsv", "environment.txt",
                   "runtime.json", "refit-attempts.jsonl")
    with ZipFile(work / "analysis-tables.zip", "w", compression=ZIP_DEFLATED) as audit:
        for filename in audit_files:
            if (work / filename).is_file():
                audit.write(work / filename, filename)
    subprocess.run([quarto, "render", "report.qmd"], cwd=work, env=env, check=True)
    if slides:
        subprocess.run([quarto, "render", "slides.qmd"], cwd=work, env=env, check=True)


def refit_identity(output):
    sources = (ROOT / "fit.R", ROOT / "renv.lock", output / "cohort.json", output / "plan.json",
               output / "results.tsv", output / "runtime.json", output / ".sensitivity" / "inputs.rds")
    return {"sha256": {path.name: digest(path) for path in sources},
            "omissions": [row["omitted_unit"] for row in read_refit_status(output / "refit-status.tsv")]}


@contextmanager
def refit_lock(directory):
    with (directory / "lock").open("a+b") as lock:
        try:
            if os.name == "nt":
                import msvcrt

                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl

                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as error:
            raise ValueError("Another process is running sensitivity for this report.") from error
        yield


def read_refit_status(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def save_refit_status(path, rows):
    next_path = path.with_suffix(".tmp")
    with next_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], delimiter="\t", quoting=csv.QUOTE_ALL)
        writer.writeheader()
        writer.writerows(rows)
    next_path.replace(path)


def run_refits(output, directory, rscript, env, workers, runtime_sha):
    ledger = output / "refit-status.tsv"
    rows = read_refit_status(ledger)
    require(rows and len({row["omitted_unit"] for row in rows}) == len(rows), "Invalid refit plan")
    pending = []
    for index, row in enumerate(rows, 1):
        result = directory / f"{index}.rds"
        if (row["status"] == "complete" and result.is_file()
                and digest(result) == row.get("checkpoint_sha256")):
            continue
        row.update(status="pending", elapsed_seconds="", error="", checkpoint_sha256="")
        pending.append((index, row))
    for row in rows:
        row.setdefault("checkpoint_sha256", "")
    save_refit_status(ledger, rows)

    jobs = iter(pending)
    next_job = next(jobs, None)
    running = {}
    with TemporaryDirectory(prefix="attempt-", dir=directory) as temporary:
        try:
            while running or next_job:
                while len(running) < workers and next_job:
                    index, row = next_job
                    next_job = next(jobs, None)
                    log = Path(temporary) / f"{index}.log"
                    result = log.with_suffix(".rds")
                    attempt = uuid4().hex
                    record_refit_event(output, attempt, row["omitted_unit"], runtime_sha, "started")
                    with log.open("wb") as handle:
                        process = subprocess.Popen([
                            rscript, "--vanilla", str(ROOT / "fit.R"), str(output), str(directory), "-",
                            "refit", str(index), str(result),
                        ], env=env, stdout=handle, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
                    running[process] = (row, result, log, monotonic(), attempt)
                for process in list(running):
                    if (code := process.poll()) is None:
                        continue
                    row, result, log, started, attempt = running.pop(process)
                    row["elapsed_seconds"] = f"{monotonic() - started:.3f}"
                    if code == 0 and result.is_file():
                        result.replace(directory / result.name)
                        row.update(status="complete", checkpoint_sha256=digest(directory / result.name))
                    else:
                        detail = " ".join(log.read_text(encoding="utf-8", errors="replace").splitlines()[-6:])
                        row.update(status="failed", error=detail or f"R did not produce a checkpoint (exit {code}).")
                    save_refit_status(ledger, rows)
                    record_refit_event(output, attempt, row["omitted_unit"], runtime_sha, row["status"],
                                       elapsed_seconds=float(row["elapsed_seconds"]), error=row["error"])
                    print(f"{row['status'].upper()} | omitted pair {row['omitted_unit']} "
                          f"({row['elapsed_seconds']}s)", flush=True)
                if running:
                    sleep(0.25)
        finally:
            for process in running:
                if process.poll() is None:
                    process.terminate()
            for process, (row, _, _, started, attempt) in running.items():
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
                record_refit_event(output, attempt, row["omitted_unit"], runtime_sha, "interrupted",
                                   elapsed_seconds=round(monotonic() - started, 3))


def method_count_table(summary):
    comparison = summary.get("method_comparison") or {}
    panel = comparison.get("panel") or {}
    modeled = summary["modeled"]
    if panel.get("status") == "complete":
        methods = [(row["method"], row.get("modeled", modeled), row["adjusted"], row["hits"])
                   for row in panel["methods"]]
    else:
        methods = [(summary["method"], modeled, summary["adjusted_p_values"], summary["fdr_hits"])]
        if comparison.get("status") == "complete":
            methods.append((comparison["alternative"], modeled,
                            comparison["alternative_adjusted"], comparison["alternative_hits"]))
    lines = ["| Method | Genes modeled | Genes with adjusted p-values | Genes at 5% FDR |",
             "| --- | ---: | ---: | ---: |"]
    lines.extend(f"| {method} | {modeled:,} | {adjusted:,} | {hits:,} |"
                 for method, modeled, adjusted, hits in methods)
    return "\n".join(lines)


def recap(audit_path):
    with ZipFile(audit_path) as audit:
        require("summary.json" in audit.namelist(), "The audit ZIP needs summary.json")
        summary = json.loads(audit.read("summary.json"))
    if summary["status"] == "hold":
        return f"Hold | {summary['reason']}"
    return f"{summary['pairs']} complete pairs. Primary fit used {summary['method']}.\n\n{method_count_table(summary)}"


def print_report_paths(output, label, summary):
    print(f"{label} | {output / 'report.html'}")
    print(f"Audit ZIP | {output / 'analysis-tables.zip'}", flush=True)
    print(f"Worked example | {output / 'worked-example' / 'index.html'}", flush=True)
    if (output / "slides.html").is_file():
        print(f"Slides | {output / 'slides.html'}", flush=True)
    if summary["status"] == "fit":
        print(f"\n{method_count_table(summary)}", flush=True)


def finish_refits(output, rscript, quarto, env, workers):
    directory = output / ".sensitivity"
    require(directory.is_dir(), "No resumable sensitivity analysis was staged for this report.")
    with refit_lock(directory):
        record = output / "runtime.json"
        require(record.is_file(), "This report predates runtime records. Resume it with its original workflow package.")
        require(read_json(directory / "identity.json") == refit_identity(output),
                "The saved fit or workflow changed. Resume with the original workflow and inputs.")
        require(read_json(record) == runtime_record(rscript, env),
                "The R runtime changed. Resume in the original environment or start a fresh fit.")
        run_refits(output, directory, rscript, env, workers, digest(record))
        with TemporaryDirectory(prefix="publish-", dir=directory) as temporary:
            work = Path(temporary)
            for path in output.iterdir():
                if path.is_file() and path.suffix != ".html" and path.name != "analysis-tables.zip":
                    shutil.copy2(path, work / path.name)
            subprocess.run([rscript, "--vanilla", str(ROOT / "fit.R"), str(work), str(directory), "-", "collect"],
                           env=env, check=True)
            render_report(work, quarto, env)
            hallmark = work / ".hallmark.gmt"
            worked_example.render(work, output / "worked-example", hallmark if hallmark.is_file() else None,
                                  rscript, env, checkpoints=directory)
            for name in ("summary.json", "pair-sensitivity.tsv", "analysis-tables.zip", "report.html"):
                (work / name).replace(output / name)
    summary = read_json(output / "summary.json")
    state = summary["sensitivity"]["status"]
    print_report_paths(output, f"SENSITIVITY {state.upper()}", summary)


def render(staged, plan_path, slides, approved_review=None, workers=1, preliminary_only=False,
           approved_preview=None, hallmark_gmt=None):
    counts, cohort, plan_bytes = resolve_cohort(staged, plan_path)
    require(cohort["decision"] != "fit" or approved_preview is not None or approved_review is not None,
            "A fit requires --approved-preview or --approved-review. Run review and obtain approval first.")
    if approved_preview is not None:
        saved = json.dumps(read_json(approved_preview), sort_keys=True)
        require(saved == json.dumps(cohort, sort_keys=True),
                "The saved preview differs from the current plan or staged inputs. Review them again.")
    require(approved_review is None or approved_review == cohort["review_id"],
            "The saved plan or its inputs differ from the approved preview. Review them again.")
    output = staged / "report"
    require(not output.exists(), f"Report already exists at {output}. Save it or prepare a new run.")
    if hallmark_gmt is not None:
        pathways.validate(hallmark_gmt)
    rscript, quarto, env = runtime()
    with TemporaryDirectory(prefix=".report-", dir=staged) as temporary:
        work = Path(temporary) / "report"
        work.mkdir()
        cohort["software"] = {"R": R_VERSION, "Quarto": QUARTO_VERSION}
        write_json(work / "cohort.json", cohort)
        (work / "plan.json").write_bytes(plan_bytes)
        for filename in ("report.qmd", "slides.qmd", "report-data.R", "style.css"):
            shutil.copyfile(ROOT / filename, work / filename)
        write_json(work / "runtime.json", runtime_record(rscript, env))
        subprocess.run([rscript, "--vanilla", str(ROOT / "fit.R"), str(work), str(counts), str(staged / "gene-info.gz")],
                       env=env, check=True)
        fit_summary = read_json(work / "summary.json")
        if cohort["decision"] == "fit" and fit_summary["status"] == "hold":
            for row in cohort["samples"]:
                if row["disposition"] == "included":
                    row["disposition"] = "eligible; fit withheld"
            write_json(work / "cohort.json", cohort)
        checkpoints = work / ".sensitivity"
        if checkpoints.is_dir():
            write_json(checkpoints / "identity.json", refit_identity(work))
        render_report(work, quarto, env, slides)
        if hallmark_gmt is not None:
            shutil.copyfile(hallmark_gmt, work / ".hallmark.gmt")
        worked_example.render(work, work / "worked-example",
                              work / ".hallmark.gmt" if hallmark_gmt is not None else None, rscript, env)
        work.rename(output)
    summary = read_json(output / "summary.json")
    needs_refits = summary.get("sensitivity", {}).get("status") == "pending"
    label = "PRELIMINARY FIT" if needs_refits else summary["status"].upper()
    print_report_paths(output, label, summary)
    if needs_refits and not preliminary_only:
        finish_refits(output, rscript, quarto, env, workers)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("prepare", help="Fetch public GEO counts and study metadata")
    prepare.add_argument("accession")
    prepare.add_argument("--question", default="")
    prepare.add_argument("--same-within-pair", action="append", default=[], metavar="FIELD")
    prepare.add_argument("--out", type=Path, required=True)
    review = commands.add_parser("annotate", help="Add reviewed annotations with public source URLs")
    review.add_argument("work", type=Path)
    review.add_argument("table", type=Path)
    review.add_argument("--out", type=Path, help="Apply replacement annotations in a new run directory")
    inspect = commands.add_parser("inspect-author", help="Show the author sample join and count issues without staging")
    inspect.add_argument("work", type=Path)
    inspect.add_argument("--plan", type=Path, required=True)
    author = commands.add_parser("stage-author", help="Verify and stage the author count file selected in a reviewed plan")
    author.add_argument("work", type=Path)
    author.add_argument("--plan", type=Path, required=True)
    preview = commands.add_parser("review", help="Show the checked cohort without fitting")
    preview.add_argument("work", type=Path)
    preview.add_argument("--plan", type=Path, required=True)
    preview.add_argument("--format", choices=("json", "markdown"), default="json")
    preview.add_argument("--save-preview", type=Path, metavar="FILE",
                         help="Save this checked preview as a new JSON file")
    pairs = commands.add_parser("review-pairs", help="Export a checked paired cohort for another analysis method")
    pairs.add_argument("matrix", type=Path, help="Expression TSV with one feature column followed by samples")
    pairs.add_argument("--samples", type=Path, required=True, help="Reviewed matrix-to-source sample TSV")
    pairs.add_argument("--plan", type=Path, required=True)
    pairs.add_argument("--out", type=Path, required=True)
    run = commands.add_parser("run", help="Check an analyst-reviewed plan and render from staged files")
    run.add_argument("work", type=Path)
    run.add_argument("--plan", type=Path, required=True)
    run.add_argument("--slides", action="store_true")
    run.add_argument("--hallmark-gmt", type=Path, help="Use the pinned local human Hallmark GMT")
    export = commands.add_parser("export", help="Write a worked example from a saved report without refitting")
    export.add_argument("report", type=Path, help="Saved report directory containing summary.json")
    export.add_argument("--out", type=Path, required=True, help="New directory for the exported example")
    export.add_argument("--hallmark-gmt", type=Path, help="Use the pinned local human Hallmark GMT")
    export.add_argument("--display-labels", nargs=2, metavar=("NUMERATOR", "DENOMINATOR"),
                        help="Short labels for the existing comparison in an archived fit")
    export.add_argument("--publication-review", type=Path, help="JSON with follow-up publication checks")
    export.add_argument("--pca-preview", type=Path, help="Trusted standalone PCA preview for this archived fit")
    export.add_argument("--volcano-label-gene", action="append", default=[], metavar="GENE_ID",
                        help="Add up to two significant genes to a separate, larger volcano plot")
    export.add_argument("--figure-notes", type=Path, help="Analyst-reviewed notes for the volcano and pathway figures")
    approval = run.add_mutually_exclusive_group()
    approval.add_argument("--approved-review", help="Require the review ID from an analyst-approved preview")
    approval.add_argument("--approved-preview", type=Path, metavar="FILE",
                          help="Require the saved JSON preview approved by the analyst")
    run.add_argument("--preliminary-only", action="store_true",
                     help="Render the primary report and leave the refits pending")
    resume = commands.add_parser("sensitivity", help="Finish pending or failed refits from the saved fit")
    resume.add_argument("work", type=Path)
    recap_command = commands.add_parser("recap", help="Show the per-method counts from a saved audit ZIP")
    recap_command.add_argument("audit", type=Path)
    for command in (run, resume):
        command.add_argument("--sensitivity-workers", metavar="1..8", type=int, choices=range(1, 9), default=1,
                             help="Number of simultaneous pair refits (default: 1)")
    run.add_argument("--leave-one-pair-out", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        if args.command == "prepare":
            stage(args.accession, args.question, args.same_within_pair, args.out.resolve())
        elif args.command == "annotate":
            annotate(args.work.resolve(), args.table.resolve(), args.out.resolve() if args.out else None)
        elif args.command == "inspect-author":
            result = inspect_author(args.work.resolve(), args.plan.resolve())
            print(json.dumps(result, indent=2, ensure_ascii=False))
        elif args.command == "stage-author":
            stage_author(args.work.resolve(), args.plan.resolve())
        elif args.command == "review-pairs":
            cohort = export_reviewed_pairs(args.matrix, args.samples, args.plan, args.out)
            status = "EXPORTED FOR METHOD REVIEW" if cohort["decision"] == "fit" else "HOLD"
            print(f"{status} | {len(cohort['verified_pairs'])} verified pairs | {args.out}")
        elif args.command == "review":
            _, cohort, _ = resolve_cohort(args.work.resolve(), args.plan.resolve())
            if args.save_preview is not None:
                with args.save_preview.open("x", encoding="utf-8") as handle:
                    json.dump(cohort, handle, indent=2, ensure_ascii=False)
                    handle.write("\n")
            if args.format == "markdown":
                print(review_markdown(cohort), end="")
            else:
                print(json.dumps(cohort, indent=2, ensure_ascii=False))
        elif args.command == "sensitivity":
            finish_refits(args.work.resolve() / "report", *runtime(), args.sensitivity_workers)
        elif args.command == "export":
            report = args.report.resolve()
            output = args.out.resolve()
            require(not output.exists(), "Choose a new directory for the exported example.")
            hallmark = args.hallmark_gmt or report / ".hallmark.gmt"
            review = publication_review(read_json(args.publication_review)) if args.publication_review else None
            require(not args.publication_review or review, "Expected the publication_review checks in the JSON.")
            worked_example.render(report, output, hallmark if args.hallmark_gmt or hallmark.is_file() else None,
                                  publication=review, pca=args.pca_preview, labels=args.display_labels,
                                  volcano_extra_labels=args.volcano_label_gene,
                                  figure_notes=worked_example.read_figure_notes(args.figure_notes)
                                  if args.figure_notes else None)
            print(f"Worked example | {output / 'index.html'}")
        elif args.command == "recap":
            print(recap(args.audit))
        else:
            render(args.work.resolve(), args.plan.resolve(), args.slides, args.approved_review,
                   args.sensitivity_workers, args.preliminary_only, approved_preview=args.approved_preview,
                   hallmark_gmt=args.hallmark_gmt)
    except KeyboardInterrupt:
        parser.exit(130, "Workflow interrupted. Saved refits can be resumed with the sensitivity command.\n")
    except (ValueError, OSError, EOFError, csv.Error, BadZipFile, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Workflow stopped: {error}\n")


if __name__ == "__main__":
    main()
