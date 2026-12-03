"""Write a findings-first HTML and Markdown report from the same saved analysis."""

import gzip
import json
import math
import re
import shutil
from textwrap import fill
from collections import Counter
from html import escape
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import urlsplit

import pathways

ROOT = Path(__file__).resolve().parent
ASSETS = ("pair-effects.png", "library-qc.png", "pca.png", "qc-sheet.png", "pca.tsv", "sample-qc.tsv",
          "pair-qc.tsv", "samples.tsv", "checks.tsv", "pair-effects.tsv", "heatmap.png", "heatmap.tsv",
          "heatmap-labels.tsv", "refit-status.tsv", "pair-addition.tsv")
PAIR_SELECTION = (
    "The fit ranks genes by adjusted p-value, then by nominal p-value, decreasing absolute fold change "
    "and gene ID. The plot shows the first ten ranked genes with available paired effects. "
    "Each dot is a patient pair. Bars give nominal 95% intervals for the across-pair mean "
    "and are descriptive after gene selection."
)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def table(path):
    return pathways.table(path) if path.is_file() else []


def gene_set(term):
    return (term.removeprefix("HALLMARK_").replace("_", " ").capitalize()
            .replace("E2f", "E2F").replace("Myc", "MYC").replace(" v1", " V1")
            .replace(" v2", " V2").replace("G2m", "G2/M"))


def contrast(cohort):
    comparison = cohort.get("comparison") or {}
    labels = comparison.get("display_labels") or comparison
    return labels.get("numerator", "Numerator condition"), labels.get("denominator", "Denominator condition")


def join_names(names):
    return ", ".join(names[:-1]) + f" and {names[-1]}" if len(names) > 1 else names[0]


def pathway_groups(pathway):
    rows = [row for row in pathway["full_fit"] if row["fdr_q_value"] <= pathways.FDR]
    return [sorted((row for row in rows if row["normalized_enrichment_score"] * sign > 0),
                   key=lambda row: (-abs(row["normalized_enrichment_score"]), row["gene_set"]))[:4]
            for sign in (1, -1)]


def pathway_figure(groups, numerator, denominator, note=None):
    maximum = max((abs(row["normalized_enrichment_score"]) for group in groups for row in group), default=1)
    sections = []
    markdown = ["| Higher in | Hallmark set | NES |",
                "| --- | --- | ---: |"]
    for condition, rows, css in zip((numerator, denominator), groups, ("higher", "lower")):
        html = []
        for row in rows:
            name = gene_set(row["gene_set"])
            score = row["normalized_enrichment_score"]
            display_score = f"{score:+.2f}".replace("-", "−")
            length = 100 * abs(score) / maximum
            html.append(f'<li><span>{escape(name)}</span><span class="score">{display_score}</span>'
                        f'<span class="track" aria-hidden="true"><i style="width:{length:.2f}%"></i></span></li>')
            markdown.append(f"| {md_text(condition)} | {name} | {display_score} |")
        if html:
            sections.append(f'<section class="{css}"><h3>Higher in {escape(condition)}</h3>'
                            f'<ul>{"".join(html)}</ul></section>')
    caption = ("Up to four sets per direction at 5% FDR, ordered by the absolute normalized "
               "enrichment score (NES).")
    interpretation, note_md = format_figure_note(note)
    technical_caption = caption + " Bar lengths use the same scale across both groups."
    if interpretation:
        technical_caption = f"<p>{technical_caption}</p>{interpretation}"
        caption += "\n\n" + note_md
    return (
        f'<figure class="pathways"><div class="pathway-groups">{"".join(sections)}</div>'
        f'<figcaption>{technical_caption}</figcaption></figure>',
        "\n".join(markdown) + "\n\n" + caption,
    )


def md_text(value):
    return (escape(str(value), quote=False).replace("\\", "\\\\").replace("[", "\\[")
            .replace("]", "\\]").replace("|", "\\|").replace("*", "\\*")
            .replace("_", "\\_").replace("`", "\\`").replace("\n", " "))


def safe_link(label, url):
    target = urlsplit(url)
    if target.scheme not in ("", "http", "https") or (not target.scheme and target.netloc):
        raise ValueError(f"Unsupported report link for {label}")
    return label, url


def read_figure_notes(path):
    notes = read_json(path)
    if not isinstance(notes, dict) or notes.keys() - {"volcano", "pathways"}:
        raise ValueError("Figure notes must be an object keyed by volcano or pathways.")
    for figure, note in notes.items():
        if not isinstance(note, dict) or not isinstance(note.get("text"), str) or not note["text"].strip():
            raise ValueError(f"A short text note is required for {figure}.")
        sources = note.get("sources", [])
        if not isinstance(sources, list):
            raise ValueError(f"Sources for {figure} must be a list.")
        for source in sources:
            label = source.get("label") if isinstance(source, dict) else None
            url = source.get("url") if isinstance(source, dict) else None
            if not isinstance(label, str) or not label.strip() or not isinstance(url, str):
                raise ValueError(f"Each source for {figure} needs a label and URL.")
            location = urlsplit(url)
            if location.scheme not in ("https", "http") or not location.netloc:
                raise ValueError(f"Use a web URL for {figure} sources.")
    return notes


def format_figure_note(note):
    if not note:
        return "", ""
    web_refs = []
    text_refs = []
    for index, source in enumerate(note.get("sources", []), 1):
        label, url = source["label"], source["url"]
        web_refs.append(f'<a href="{escape(url)}" aria-label="{escape(label)}">{index}</a>')
        link = url.replace(" ", "%20").replace(">", "%3E")
        text_refs.append(f"[{index}](<{link}>)")
    web = f'<p class="figure-note">{escape(note["text"])}'
    if web_refs:
        web += " <sup>" + " ".join(web_refs) + "</sup>"
    return web + "</p>", " ".join([md_text(note["text"]), *text_refs])


def render_blocks(blocks):
    html, markdown = [], []
    for kind, value in blocks:
        if kind == "links":
            html.append("<p>" + " · ".join(f'<a href="{escape(url)}">{escape(label)}</a>'
                                             for label, url in value) + "</p>")
            markdown.append(" · ".join(f"[{md_text(label)}]({url.replace(' ', '%20')})" for label, url in value))
        elif kind == "figure":
            name, alt, *notes = value
            caption, caption_md = format_figure_note(notes[0] if notes else None)
            figure = f'<figure><img src="{name}" alt="{escape(alt)}">'
            if caption:
                figure += f"<figcaption>{caption}</figcaption>"
            html.append(figure + "</figure>")
            markdown.append(f"![{md_text(alt)}]({name})")
            if caption_md:
                markdown.append(caption_md)
        elif kind == "chart":
            web, text = value
            html.append(web)
            markdown.append(text)
        elif kind == "checklist":
            rows = [([row["check"], row["status"], row["finding"]], row.get("source")) for row in value]
            html.append('<ul class="checks">' + ''.join(
                f'<li><strong>{escape(parts[0])}</strong> · {escape(parts[1])}. {escape(parts[2])}'
                + (f' <a href="{escape(url)}">Source</a>' if url else "") + "</li>"
                for parts, url in rows) + "</ul>")
            markdown.append("\n".join(
                f"- **{md_text(parts[0])}** · {md_text(parts[1])}. {md_text(parts[2])}"
                + (f" [Source]({url})" if url else "") for parts, url in rows))
        else:
            tag = {"title": "h1", "heading": "h2", "lead": "p", "text": "p"}[kind]
            body = escape(value)
            slug = f' id="{re.sub(r"[^a-z0-9]+", "-", value.lower()).strip("-")}"' if kind == "heading" else ""
            html.append(f"<{tag}{slug}>" + (f"<strong>{body}</strong>" if kind == "lead" else body) + f"</{tag}>")
            text = md_text(value)
            markdown.append({"title": "# " + text, "heading": "## " + text,
                             "lead": f"**{text}**", "text": text}[kind])
    return "\n".join(html), "\n\n".join(markdown) + "\n"


def report_blocks(cohort, summary, available, pathway=None, figure_notes=None):
    notes = figure_notes or {}
    numerator, denominator = contrast(cohort)
    # A generic GEO title usually describes the entire deposit. Use the checked contrast for a fit.
    fit = summary["status"] == "fit"
    title = f"{numerator[:1].upper()}{numerator[1:]} versus {denominator}" if fit else cohort["accession"]
    blocks = [("title", title)]
    question = cohort.get("question")
    publication = {row["check"]: row for row in cohort.get("publication_review", [])}
    fixture = cohort.get("count_fixture")
    if fixture:
        blocks.append(("text", f"Synthetic test matrix. {fixture['description']}"))
    if not fit:
        blocks += [("lead", "Analysis held"), ("text", summary["reason"])]
        if question:
            blocks.append(("text", question))
        if summary.get("qc") and summary.get("pairs"):
            pairs = summary["pairs"]
            noun = "pair" if pairs == 1 else "pairs"
            blocks.append(("text", f"{pairs} eligible {noun} reached count QC. No differential fit ran."))
        if (cohort.get("assay_review") or {}).get("kind") == "single_cell" and "Methods" in publication:
            blocks.append(("text", publication["Methods"]["finding"]))
    else:
        hits, adjusted, modeled = (summary[k] for k in ("fdr_hits", "adjusted_p_values", "modeled"))
        counts = f"{hits:,} of {adjusted:,} tested genes met 5% FDR."
        if hits == 0:
            counts = f"No individual genes met 5% FDR among {adjusted:,} tested."
        if adjusted == 0:
            counts = "The fit produced no adjusted p-values."
        if modeled != adjusted:
            counts += f" The fit modeled {modeled:,} genes."
        groups = pathway_groups(pathway) if pathway and "full_fit" in pathway else [[], []]
        top = sorted(groups[0] + groups[1],
                     key=lambda row: (-abs(row["normalized_enrichment_score"]), row["gene_set"]))[:3]
        relevant_stable = top and all(row["gene_set"] in pathway["stable"] for row in top)
        if top:
            for rows, condition in zip(groups, (numerator, denominator)):
                direction_names = [gene_set(row["gene_set"]) for row in top if row in rows]
                if direction_names:
                    blocks.append(("lead", f"{join_names(direction_names)} ranked higher in {condition}."))
        else:
            blocks.append(("lead", counts))
        if question:
            blocks.append(("text", question))
        study = publication.get("Paper")
        if study and study["status"] == "Checked":
            blocks.append(("text", study["finding"]))
        cohort_line = f"The comparison used {summary['pairs']} matched pairs."
        count_input = cohort.get("count_input") or {}
        method = summary["method"]
        if fixture:
            cohort_line += f" {method} used the synthetic test matrix."
        elif count_input:
            units = "fractional count estimates" if count_input.get("fractional_values") else "count matrix"
            cohort_line += f" {method} used the authors’ {units}."
        elif cohort.get("counts_sha256"):
            cohort_line += f" {method} used the NCBI-generated count matrix."
        else:
            cohort_line += f" The primary method was {method}."
        records, columns = cohort.get("records_in_geo", 0), cohort.get("count_columns", 0)
        if records > columns:
            cohort_line += f" {columns} of {records} GEO sample records had count columns."
            missing_roles = {}
            for row in cohort.get("samples", []):
                if row["disposition"] == "no count column" and row.get("unit"):
                    missing_roles.setdefault(row["unit"], set()).add(row["group"])
            missing_pairs = sum(roles >= {"numerator", "denominator"} for roles in missing_roles.values())
            if missing_pairs == 1:
                cohort_line += " One pair lacked both count columns."
            elif missing_pairs:
                cohort_line += f" Both count columns were absent for {missing_pairs} pairs."
        blocks.append(("text", cohort_line))
        if hits == 0:
            blocks.append(("text", "Changes may be present below the detection limits of this cohort."))
        if pathway is None:
            blocks.append(("text", "Pathway enrichment was outside this run."))
        if "Published comparison" in publication:
            blocks.append(("checklist", [publication["Published comparison"]]))
        if groups[0] or groups[1]:
            lead = "The pathway result is exploratory."
            if "pathways" not in notes:
                lead += " In bulk tissue, differences in cell composition and within-cell expression can both contribute."
            blocks.append(("text", lead))
            blocks.append(("heading", "Exploratory pathway results"))
            blocks.append(("chart", pathway_figure(groups, numerator, denominator, notes.get("pathways"))))
        if pathway and "full_fit" in pathway:
            full = pathway["full_fit"]
            passed = sum(row["fdr_q_value"] <= pathways.FDR for row in full)
            blocks.append(("text", f"{passed} of {len(full)} Hallmark sets met 5% FDR."))
            if relevant_stable:
                blocks.append(("text", f"The headline sets kept their direction and met 5% FDR "
                                       f"in all {pathway['refits_completed']} leave-one-pair-out refits."))
            elif pathway["refits_requested"]:
                blocks.append(("text", f"Pathway estimates were available for {pathway['refits_completed']} "
                                       f"of {pathway['refits_requested']} planned pair omissions."))
            else:
                blocks.append(("text", "The saved fit did not include pathway estimates from pair omissions."))
            blocks.append(("links", [("Hallmark results and refits", "hallmark-results.tsv")]))
        elif pathway:
            blocks.append(("text", pathway["reason"]))
        if hits:
            blocks.append(("heading", "Paired expression results"))
            if top:
                blocks.append(("text", counts))
            direction = summary.get("effect_directions", {})
            if direction:
                blocks.append(("text", f"{direction['higher']:,} had higher expression in {numerator} "
                                       f"and {direction['lower']:,} had lower expression."))
            if "volcano.png" in available:
                blocks.append(("figure", ("volcano.png", "Gene-level effects with the top discoveries labeled",
                                          notes.get("volcano"))))
        links = [("Full gene results", "results.tsv.gz")]
        if "volcano-selected-genes.png" in available:
            links.append(("Larger volcano plot with selected genes", "volcano-selected-genes.png"))
        elif hits and "volcano.png" in available:
            links.append(("Full-size volcano plot", "volcano.png"))
        if hits and "paired-heatmap.png" in available:
            links.append(("Heatmap of within-pair changes", "paired-heatmap.png"))
        elif hits and "heatmap.png" in available:
            links.append(("Selected-gene heatmap", "heatmap.png"))
        blocks.append(("links", links))
        addition = summary.get("pair_addition")
        if addition:
            blocks.append(("heading", "What changed when a pair was added"))
            recovered = len((cohort.get("pair_addition") or {}).get("missing_from_ncbi", []))
            if recovered:
                noun = "sample" if recovered == 1 else "samples"
                blocks.append(("text", f"The authors’ count file included {recovered} {noun} missing from the "
                                       f"NCBI count matrix, bringing the comparison to {addition['expanded_pairs']} pairs."))
            blocks.append(("text", f"Both the {addition['reference_pairs']}-pair and "
                                   f"{addition['expanded_pairs']}-pair fits tested the same {addition['genes']:,} genes "
                                   "using the authors’ counts."))
            smaller, larger = addition["reference_hits"], addition["expanded_hits"]
            comparison_counts = (f"Both fits returned {larger:,} genes at 5% FDR." if smaller == larger else
                                 f"{smaller:,} genes met 5% FDR in the smaller fit and {larger:,} in the larger fit.")
            blocks.append(("text", comparison_counts))
            if "pair-addition.tsv" in available:
                blocks.append(("links", [("Results for both fits", "pair-addition.tsv")]))
        if "pair-effects.png" in available:
            blocks.extend([("heading", "Changes within each pair" if hits else "Exploratory gene plots"),
                           ("text", PAIR_SELECTION)])
            effects = [("Values for each matched pair", "pair-effects.tsv")]
            if hits:
                blocks.append(("figure", ("pair-effects.png", "Within-pair changes for selected genes")))
            else:
                effects.insert(0, ("Selected-gene paired effects", "pair-effects.png"))
                if "volcano.png" in available:
                    effects.append(("Volcano plot", "volcano.png"))
                if "paired-heatmap.png" in available:
                    effects.append(("Heatmap of within-pair changes", "paired-heatmap.png"))
            blocks.append(("links", effects))
        sensitivity = summary.get("sensitivity") or {}
        state = sensitivity.get("status")
        if state == "complete":
            blocks.append(("text", f"Among {sensitivity['primary_hits']:,} full-fit discoveries, "
                                   f"{sensitivity['stable_direction']:,} kept the same direction and "
                                   f"{sensitivity['stable_fdr']:,} met 5% FDR in all "
                                   f"{sensitivity['refits']} leave-one-pair-out refits."))
        elif state in ("pending", "incomplete"):
            blocks.append(("text", f"Gene-level refits complete: {sensitivity.get('refits', 0)} "
                                   f"of {sensitivity['requested']}."))
        elif sensitivity.get("reason"):
            blocks.append(("text", f"Gene-level leave-one-pair-out refits were skipped. {sensitivity['reason']}"))
        comparison_results = summary.get("method_comparison") or {}
        panel = comparison_results.get("panel") or {}
        if panel.get("status") == "complete":
            methods = join_names([row["method"] for row in panel["methods"]])
            blocks.append(("text", f"{panel['all_same_direction']:,} genes met 5% FDR with the same direction "
                                   f"in {methods} in this cohort."))
        blocks.append(("heading", "Study design and sample checks"))
        comparison = cohort["comparison"]
        version = summary.get("method_version")
        method_name = f"{method} {version}" if version else method
        blocks.append(("text", f"{method_name} estimated the difference within pairs. "
                               f"Positive estimates mean higher expression in {numerator}."))
        minimum = comparison.get("min_total_count")
        if minimum is not None:
            prefilter = "the reference pairs for both fits" if addition else "the selected samples"
            blocks.append(("text", f"Genes needed at least {minimum} total counts across {prefilter}. "
                                   "Gene-level p-values were adjusted by the Benjamini–Hochberg method."))
        if comparison_results.get("status") == "unavailable" and comparison_results.get("reason"):
            blocks.append(("text", comparison_results["reason"]))
        if not cohort.get("sequencing_qc"):
            blocks.append(("text", "Raw-read quality was not verified."))
        omitted = Counter(row["disposition"] for row in cohort["samples"] if row["disposition"] != "included")
        for reason, count in omitted.items():
            noun = "sample" if count == 1 else "samples"
            blocks.append(("text", f"Excluded {count} {noun} ({reason})."))
        qc = summary.get("qc") or {}
        if qc.get("count_total_range"):
            low, high = qc["count_total_range"]
            blocks.append(("text", f"The smallest retained library had {low / 1e6:.1f} million counts. "
                                   f"The largest had {high / 1e6:.1f} million."))
        if qc.get("detected_range"):
            low, high = qc["detected_range"]
            blocks.append(("text", f"Included libraries had {low:,} to {high:,} detected genes."))
        if "library-qc.png" in available:
            blocks.append(("figure", ("library-qc.png", "Library totals and detected genes in the fitted samples")))
        if "pca.png" in available:
            pca_summary = summary.get("pca") or {}
            if pca_summary.get("axes_overlap"):
                blocks.append(("text", "The two conditions overlapped along both of the first two principal components."))
            largest = pca_summary.get("largest")
            if largest:
                before, after = largest["denominator"], largest["numerator"]
                blocks.append(("text", f"{before} and {after} had the largest within-pair shift on those two axes. "
                                       "Both samples were retained."))
            blocks.append(("figure", ("pca.png", "Sample PCA from the fitted count matrix")))
            if "pca.html" in available:
                blocks.append(("links", [("Explore sample annotations in the PCA", "pca.html")]))
    blocks.append(("heading", "Sources and downloads"))
    if cohort.get("publication_review"):
        if cohort.get("publication_review_added_on_export"):
            blocks.append(("text", "Publication and supplement checks were recorded after this fit."))
        checks = [row for row in cohort["publication_review"]
                  if not fit or row["check"] != "Published comparison"]
        for row in checks:
            if row.get("source"):
                safe_link("Publication check", row["source"])
        blocks.append(("checklist", checks))
    else:
        blocks.append(("text", "The saved run did not record a publication and supplement review."))
    if cohort.get("sequencing_qc"):
        for row in cohort["sequencing_qc"]:
            if row.get("source"):
                safe_link("Sequencing check", row["source"])
        blocks.append(("checklist", cohort["sequencing_qc"]))
    access = cohort["accession"]
    links = [safe_link(access, cohort.get("sources", {}).get("series") or
                       f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={access}")]
    count_input = cohort.get("count_input") or {}
    if count_input.get("url"):
        links.append(safe_link("Authors’ count file", count_input["url"]))
    if cohort.get("sources", {}).get("counts"):
        label = "Original public matrix" if fixture else "NCBI count matrix"
        links.append(safe_link(label, cohort["sources"]["counts"]))
    for label, filename in (("Sample decisions", "samples.tsv"), ("Run checks", "checks.tsv"),
                            ("Library QC values", "sample-qc.tsv"), ("PCA values", "pca.tsv"),
                            ("Refit status", "refit-status.tsv"), ("Run record", "run-record.json")):
        if filename in available:
            links.append((label, filename))
    if pathway and "settings" in pathway:
        blocks.append(("text", f"{pathway['software']} ranked {pathway['ranked_genes']:,} genes by their signed "
                               "Wald statistics. FDR was adjusted across eligible sets in each fit."))
        links.append(safe_link(pathway["collection"], pathway["collection_url"]))
    blocks.append(("links", links))
    return title, blocks


def volcano_labels(points, gene_labels, additional_ids=()):
    ranked = sorted(points, key=lambda row: (row[0], -abs(row[1]), row[3]))
    selected_ids = {row[3] for row in ranked[:2]} | set(additional_ids)
    return [
        (change, height, gene_labels.get(identifier) or f"Gene {identifier}")
        for _, change, height, identifier in ranked if identifier in selected_ids
    ]


def write_volcano(result_path, output, numerator, denominator, additional_ids=()):
    if len(additional_ids) > 2 or len(set(additional_ids)) != len(additional_ids):
        raise ValueError("Choose up to two distinct additional volcano labels.")
    # The fit and base report work without the optional plotting environment.
    try:
        import matplotlib
    except ImportError as error:
        if additional_ids:
            raise ValueError("Install Matplotlib to export the larger volcano plot.") from error
        return
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    groups = {"lower": ([], []), "higher": ([], []), "other": ([], [])}
    discoveries = {"lower": [], "higher": []}
    gene_labels = {row["gene_id"]: row["gene_symbol"] for row in table(result_path.parent / "heatmap-labels.tsv")}
    rows = table(result_path)
    for row in rows:
        if row["padj"] in ("NA", "NaN", "") or row["log2FoldChange"] in ("NA", "NaN", ""):
            continue
        q, change = float(row["padj"]), float(row["log2FoldChange"])
        if not (math.isfinite(q) and 0 <= q <= 1 and math.isfinite(change)):
            continue
        group = "other" if q > pathways.FDR or change == 0 else ("higher" if change > 0 else "lower")
        groups[group][0].append(change)
        height = -math.log10(max(q, 1e-300))
        groups[group][1].append(height)
        if group in discoveries:
            discoveries[group].append((q, change, height, row["gene_id"]))
    from matplotlib.ticker import MaxNLocator

    if additional_ids:
        for identifier in additional_ids:
            count = sum(len(volcano_labels(points, gene_labels, (identifier,)))
                        - len(volcano_labels(points, gene_labels)) for points in discoveries.values())
            if count != 1:
                raise ValueError(f"Additional volcano label {identifier} needs a significant, unlabelled result.")

    ink, muted, line = "#192822", "#4d5d59", "#dee7e3"
    blue, rust = "#226789", "#a6462c"
    direction_labels = {
        "lower": fill(f"Higher in {denominator}", 34),
        "higher": fill(f"Higher in {numerator}", 34),
    }
    extra_lines = max(label.count("\n") for label in direction_labels.values())
    fig, ax = plt.subplots(figsize=(10, 6) if additional_ids else (7.2, 4.7))
    top = .79 if additional_ids else .85
    fig.subplots_adjust(left=.12, right=.967, top=max(.62, top - .04 * extra_lines), bottom=.19)
    if additional_ids:
        fig.text(.12, .955, "Selected genes", fontsize=18, weight="bold", color=ink, va="top")
    for key, color, size, alpha in (("other", "#84958e", 4, .24),
                                    ("lower", blue, 7, .52),
                                    ("higher", rust, 7, .52)):
        x, y = groups[key]
        ax.scatter(x, y, s=size, c=color, alpha=alpha, edgecolors="none", zorder=3)

    cutoff = -math.log10(pathways.FDR)
    extent = max(1.0, max((abs(value) for x, _ in groups.values() for value in x), default=0)) * 1.055
    maximum = max(cutoff, max((value for _, y in groups.values() for value in y), default=0))
    ymax = maximum * 1.075
    ax.set(xlim=(-extent, extent), ylim=(-.025 * maximum, ymax))
    ax.set_axisbelow(True)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6, symmetric=True))
    ax.grid(axis="y", color=line, linewidth=.75)
    ax.axvline(0, color="#8c9a94", linewidth=.9, zorder=2)
    ax.axhline(cutoff, color="#53655e", linewidth=.9, linestyle=(0, (4, 3)), zorder=2)
    ax.annotate("5% FDR", (1, cutoff), xycoords=ax.get_yaxis_transform(), xytext=(-5, 4),
                textcoords="offset points", ha="right", color=muted, fontsize=9,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 2.5}, zorder=5)
    ax.set_xlabel("Log₂ fold change", color=ink, fontsize=12, labelpad=8)
    ax.set_ylabel("−log₁₀ adjusted p-value", color=ink, fontsize=12, labelpad=8)
    ax.tick_params(colors=muted, labelsize=10, length=3, width=.7, pad=5)
    ax.spines[["top", "right"]].set_visible(False)
    for spine in ("bottom", "left"):
        ax.spines[spine].set_color("#84958e")
        ax.spines[spine].set_linewidth(.75)

    for side, x, align, color in (("lower", 0, "left", blue), ("higher", 1, "right", rust)):
        label = direction_labels[side]
        count = len(discoveries[side])
        noun = "gene" if count == 1 else "genes"
        ax.text(x, 1.10, label, transform=ax.transAxes, ha=align, va="bottom",
                fontsize=11, weight="bold", color=color, linespacing=1.08)
        ax.text(x, 1.027, f"{count:,} {noun} at 5% FDR", transform=ax.transAxes,
                ha=align, va="bottom", fontsize=10, color=muted)
        labels = volcano_labels(discoveries[side], gene_labels, additional_ids)
        ymin, _ = ax.get_ylim()
        positions = [min(.93, max(.14, (height - ymin) / (ymax - ymin))) for _, height, _ in labels]
        if len(positions) == 2 and positions[0] - positions[1] < .13:
            first = min(.93, max(.27, sum(positions) / 2 + .065))
            positions = [first, first - .13]
        elif len(positions) > 2:
            center = sum(positions) / len(positions)
            for index in range(1, len(positions)):
                positions[index] = min(positions[index], positions[index - 1] - .10)
            shift = center - sum(positions) / len(positions)
            shift = min(.93 - positions[0], max(.14 - positions[-1], shift))
            positions = [position + shift for position in positions]
        label_x = .06 if side == "lower" else .94
        for (change, height, gene), y in zip(labels, positions):
            ax.scatter(change, height, s=46, facecolors="white", edgecolors=color, linewidths=1.1, zorder=5)
            ax.scatter(change, height, s=13, c=color, edgecolors="none", zorder=6)
            ax.annotate(gene, (change, height), xytext=(label_x, y),
                        textcoords="axes fraction", ha=align, va="center",
                        fontsize=12, weight="bold", color=ink, zorder=7,
                        arrowprops={"arrowstyle": "-", "color": color, "lw": .8, "shrinkB": 5},
                        bbox={"facecolor": "white", "edgecolor": "none", "alpha": .92, "pad": 2})

    note = "Each point is a gene. Gray genes did not meet 5% FDR."
    if not any(discoveries.values()):
        note = "No genes met the 5% FDR cutoff." if groups["other"][0] else "No genes had plottable adjusted p-values."
    if additional_ids:
        names = join_names([gene_labels.get(identifier) or f"Gene {identifier}" for identifier in additional_ids])
        fig.text(.12, .074, f"Additional labels for context are {names}.",
                 color=muted, fontsize=10)
    fig.text(.12, .035, note, color=muted, fontsize=10)
    fig.savefig(output, dpi=210, facecolor="white")
    plt.close(fig)



def write_paired_heatmap(work, output, numerator, denominator):
    effects = table(work / "pair-effects.tsv")
    labels = table(work / "heatmap-labels.tsv")
    units = list(dict.fromkeys(row["unit"] for row in effects))
    if not labels or not 2 <= len(units) <= 24:
        return
    try:
        import matplotlib
    except ImportError:
        return
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    changes = {(row["gene_id"], row["unit"]): float(row["change"])
               for row in effects if row["change"] not in ("NA", "NaN", "")}
    genes = [row for row in labels if any((row["gene_id"], unit) in changes for unit in units)]
    if not genes:
        return
    matrix = [[changes.get((gene["gene_id"], unit), math.nan) for unit in units] for gene in genes]
    limit = max((abs(value) for row in matrix for value in row if math.isfinite(value)), default=1) or 1
    figure, ax = plt.subplots(figsize=(min(9, 4.7 + .3 * len(units)), 6.7), layout="constrained")
    image = ax.imshow(matrix, cmap="RdBu_r", vmin=-limit, vmax=limit, aspect="auto")
    ax.set_xticks(range(len(units)), [f"Pair {index}" for index in range(1, len(units) + 1)],
                  rotation=45 if len(units) > 8 else 0, fontsize=8)
    ax.set_yticks(range(len(genes)), [row["label"] for row in genes], fontsize=9)
    ax.set_title("Within-pair expression changes", loc="left")
    figure.colorbar(image, ax=ax, label=f"Log₂ normalized expression · {numerator} minus {denominator}")
    if len(units) <= 8:
        for y, row in enumerate(matrix):
            for x, value in enumerate(row):
                if math.isfinite(value):
                    ax.text(x, y, f"{value:+.1f}", ha="center", va="center",
                            color="white" if abs(value) > .65 * limit else "#192822", fontsize=8)
    figure.savefig(output, dpi=170, facecolor="white")
    plt.close(figure)


def render(work, target, gmt=None, rscript="Rscript", env=None, checkpoints=None,
           publication=None, pca=None, labels=None, volcano_extra_labels=(), figure_notes=None):
    cohort, summary = (read_json(work / file) for file in ("cohort.json", "summary.json"))
    if volcano_extra_labels and summary["status"] != "fit":
        raise ValueError("Additional volcano labels need a completed fit.")
    if labels and summary["status"] == "fit":
        cohort["comparison"]["display_labels"] = dict(zip(("numerator", "denominator"), labels))
    if publication:
        cohort["publication_review"] = publication
        cohort["publication_review_added_on_export"] = True
    with TemporaryDirectory(prefix=".worked-example-", dir=target.parent) as temporary:
        output = Path(temporary)
        for file in ASSETS:
            if (work / file).is_file():
                shutil.copyfile(work / file, output / file)
        pathway = pathways.analyze(work, output, gmt, rscript, env, checkpoints)
        if summary["status"] == "fit":
            with (work / "results.tsv").open("rb") as source, (output / "results.tsv.gz").open("wb") as raw:
                with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as compressed:
                    shutil.copyfileobj(source, compressed)
            write_volcano(work / "results.tsv", output / "volcano.png", *contrast(cohort))
            if volcano_extra_labels:
                write_volcano(work / "results.tsv", output / "volcano-selected-genes.png",
                              *contrast(cohort), additional_ids=volcano_extra_labels)
            write_paired_heatmap(work, output / "paired-heatmap.png", *contrast(cohort))
        record = {"accession": cohort["accession"], "review_id": cohort.get("review_id"),
                  "count_matrix_sha256": cohort.get("counts_sha256"), "comparison": cohort.get("comparison"),
                  "count_input": cohort.get("count_input"), "count_fixture": cohort.get("count_fixture"),
                  "fit": summary, "pathways": pathway, "publication_review": cohort.get("publication_review"),
                  "publication_review_added_on_export": bool(publication)}
        if volcano_extra_labels:
            record["additional_volcano_gene_ids"] = list(volcano_extra_labels)
        if figure_notes:
            record["figure_notes"] = figure_notes
        if (work / "runtime.json").is_file():
            record["runtime"] = read_json(work / "runtime.json")
        if (work / "results.tsv").is_file():
            record["results_sha256"] = pathways.sha256(work / "results.tsv")
        (output / "run-record.json").write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n",
                                                encoding="utf-8")
        if pca:
            shutil.copyfile(pca, output / "pca.html")
        available = {path.name for path in output.iterdir()}
        title, blocks = report_blocks(cohort, summary, available, pathway, figure_notes)
        html, markdown = render_blocks(blocks)
        css = (ROOT / "worked-example.css").read_text(encoding="utf-8")
        document = (f'<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
                    f'<meta name="viewport" content="width=device-width, initial-scale=1">\n'
                    f'<title>{escape(title)}</title><style>{css}</style></head>\n<body>'
                    f'<main><nav><a href="index.md">Markdown source</a></nav><article>{html}</article></main></body></html>\n')
        (output / "index.html").write_text(document, encoding="utf-8")
        (output / "index.md").write_text(markdown, encoding="utf-8")
        if not target.exists():
            output.rename(target)
            return
        for file in sorted(output.iterdir(), key=lambda path: path.suffix in (".html", ".md")):
            file.replace(target / file.name)
