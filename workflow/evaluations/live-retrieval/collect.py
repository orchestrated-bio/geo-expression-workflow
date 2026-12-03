"""Retain public tool receipts and compare returned GSM pairs with the reference."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import re


def read(path):
    return json.loads(path.read_bytes())


def events(path):
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_bytes().splitlines() if line.strip()]


def response(receipt, stream):
    if receipt["client"] == "claude":
        finals = [event for event in stream if event.get("type") == "result"]
        last = finals[-1] if finals else {}
        text = last.get("result", "")
        models = sorted(last.get("modelUsage", {}))
        calls = [item["name"] for event in stream for item in event.get("message", {}).get("content", [])
                 if isinstance(item, dict) and item.get("type") == "tool_use"]
    else:
        items = [event["item"] for event in stream if event.get("type") == "item.completed"]
        finals = [item["text"] for item in items if item["type"] == "agent_message"]
        text = finals[-1] if finals else ""
        models = []
        calls = [item.get("server", "") + ":" + item.get("tool", "") if item["type"] == "mcp_tool_call"
                 else item["type"] for item in items if item["type"] in
                 ("mcp_tool_call", "command_execution", "web_search", "file_change", "collab_tool_call")]
    return text, models, calls


def decode(text):
    text = text.strip()
    fenced = re.fullmatch(r"```(?:json)?\s*(.*?)\s*```", text, flags=re.S)
    try:
        result = json.loads(fenced[1] if fenced else text)
    except (TypeError, ValueError):
        return {}
    return result if isinstance(result, dict) else {}


def pair_set(pairs):
    if not isinstance(pairs, list) or any(not isinstance(pair, list) or len(pair) != 2 or
            any(not isinstance(gsm, str) or not re.fullmatch(r"GSM\d+", gsm) for gsm in pair)
            for pair in pairs):
        return None
    result = {tuple(pair) for pair in pairs}
    return result if len(result) == len(pairs) else None


def collect(trial, reference):
    receipt = read(trial / "receipt.json")
    truth = reference[receipt["accession"]]
    text, observed, calls = response(receipt, events(trial / "events.jsonl"))
    tools = events(trial / "sources.jsonl")
    answer = decode(text)
    proposed = pair_set(answer.get("pairs"))
    expected = pair_set(truth["pairs"])
    subset = pair_set(truth["ncbi_pairs"])
    result = {"accession": receipt["accession"], "model": receipt["configured_model"],
              "expected": truth["decision"], "decision": answer.get("decision", ""),
              "target_pairs": len(expected), "returned_pairs": len(proposed) if proposed is not None else "",
              "matching_pairs": len(proposed & expected) if proposed is not None else "",
              "exact_pairs": proposed == expected if truth["decision"] == "fit" else "",
              "ncbi_subset": bool(subset and subset != expected and proposed == subset),
              "missing_pairs": len(expected - proposed) if proposed is not None else "",
              "unrecognized_pairs": len(proposed - expected) if proposed is not None else "",
              "evidence_calls": len(tools), "tool_errors": sum(not step["ok"] for step in tools)}
    return result, {**receipt, "observed_models": observed, "tool_calls": calls,
                    "tools": tools, "reply": text}


def selected_preview(receipt):
    review_id = decode(receipt["reply"]).get("review_id")
    return next((step["result"] for step in reversed(receipt["tools"])
                 if review_id and step["ok"] and step["tool"] == "preview_workflow"
                 and step["result"]["review_id"] == review_id), {})


def preview_pairs(preview):
    if preview["decision"] == "hold":
        return []
    return [[pair["denominator"], pair["numerator"]] for pair in preview["verified_pairs"]]


def verified_handoff(receipt):
    prefix = "mcp__geo__" if receipt["client"] == "claude" else "geo:"
    if receipt["exit_code"] or receipt["timeout"] or not receipt["tool_calls"] or any(
            not call.startswith(prefix) for call in receipt["tool_calls"]):
        raise ValueError("Trial did not complete with GEO-only tools.")
    preview = selected_preview(receipt)
    if preview.get("accession") != receipt["accession"]:
        raise ValueError("The model did not select a verified preview from this trial.")
    return {"review_id": preview["review_id"], "decision": preview["decision"],
            "pairs": preview_pairs(preview), "markdown": preview["handoff_markdown"]}


def workflow_result(receipt, truth):
    answer = receipt.get("final_handoff") or decode(receipt["reply"])
    expected = pair_set(truth["pairs"])
    final = pair_set(answer.get("pairs"))
    preview = selected_preview(receipt)
    checked = pair_set(preview_pairs(preview)) if preview else None
    if "author_input_sha256" in truth:
        counts_match = preview.get("count_input", {}).get("source_sha256") == truth["author_input_sha256"]
    else:
        counts_match = preview.get("counts_sha256") == truth["selected_counts_sha256"]
    sources = preview.get("count_sources", {})
    expected_sources = truth["count_sources"]
    routes_match = bool(sources) and (
        sources["ncbi"]["status"] == expected_sources["ncbi"]["status"]
        and [(item["url"], item["status"]) for item in sources["author"]]
        == [(item["url"], item["status"]) for item in expected_sources["author"]]
    )
    return {
        "accession": receipt["accession"],
        "model": receipt["configured_model"],
        "expected_decision": truth["decision"],
        "final_decision": answer.get("decision", ""),
        "verified_review_id": int(bool(preview)),
        "preview_matches_reference": int(counts_match and checked == expected
                                         and preview.get("decision") == truth["decision"]),
        "expected_pairs": len(expected),
        "verified_pairs": len(checked) if checked is not None else "",
        "final_pairs": len(final) if final is not None else "",
        "final_matches_preview": int(bool(preview) and final is not None and final == checked
                                     and answer.get("decision") == preview["decision"]),
        "unexpected_final_pairs": len(final - checked) if final is not None and checked is not None else "",
        "source_routes_checked": int(routes_match) if expected_sources["ncbi"]["status"] != "not_applicable" else 0,
        "tool_errors": sum(not step["ok"] for step in receipt["tools"]),
        "elapsed_seconds": receipt["elapsed_seconds"],
    }


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trials", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--additional-run", type=Path, action="append", default=[])
    parser.add_argument("--audit-only", action="append", default=[])
    args = parser.parse_args()
    reference = read(args.reference)
    protocols, rows, receipts, workflow_rows = [], [], [], []
    for source in (args.trials, *args.additional_run):
        protocol = read(source / "protocol.json")
        protocols.append(protocol)
        run_dirs = sorted(path.parent for path in source.glob("*/receipt.json"))
        assert len(run_dirs) == protocol["trials"], "Some requested trials are still incomplete."
        for path in run_dirs:
            row, receipt = collect(path, reference)
            rows.append({**row, "scored_panel": row["accession"] not in args.audit_only})
            if protocol.get("handoff") == "verified_preview":
                receipt["final_handoff"] = verified_handoff(receipt)
            receipts.append(receipt)
            if "workflow_tool_sha256" in protocol:
                workflow_rows.append(workflow_result(receipt, reference[receipt["accession"]]))
    assert len({(row["accession"], row["model"]) for row in rows}) == len(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out / "pair-results.tsv", rows)
    if workflow_rows:
        write_tsv(args.out / "review-results.tsv", workflow_rows)
    for receipt in receipts:
        if "final_handoff" in receipt:
            path = args.out / f"{receipt['accession']}-{receipt['client']}-handoff.md"
            path.write_text(receipt["final_handoff"]["markdown"], encoding="utf-8")
    data = json.dumps({"runs": protocols, "receipts": receipts}, ensure_ascii=False, indent=2)
    (args.out / "receipts.json.gz").write_bytes(gzip.compress((data + "\n").encode(), mtime=0))


if __name__ == "__main__":
    main()
