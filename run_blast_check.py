#!/usr/bin/env python3
"""Rate-limited NCBI BLASTn check for selected siRNA guide strands."""

from __future__ import annotations

import argparse
import os
import re
import sys
import time
import xml.etree.ElementTree as ET
import zipfile
from io import BytesIO
from pathlib import Path
from typing import Any

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parent
BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
MIN_REQUEST_INTERVAL_SECONDS = 10.0
MIN_RID_POLL_INTERVAL_SECONDS = 60.0
SESSION = requests.Session()
SESSION.headers.update(
    {"User-Agent": "RRM2-siRNA-design-workflow/1.0 (optional NCBI BLAST check)"}
)
if email := __import__("os").environ.get("NCBI_EMAIL"):
    SESSION.headers["User-Agent"] += f"; {email}"
LAST_REQUEST = 0.0


def blast_request(params: dict[str, Any], timeout: float, *, raw: bool = False) -> str | bytes:
    """Make one BLAST request with a 10-second global rate limit."""
    global LAST_REQUEST
    wait = MIN_REQUEST_INTERVAL_SECONDS - (time.monotonic() - LAST_REQUEST)
    if wait > 0:
        time.sleep(wait)
    params.setdefault("tool", "rrm2_sirna_design_workflow")
    if email := os.environ.get("NCBI_EMAIL"):
        params.setdefault("email", email)
    response = SESSION.get(BLAST_URL, params=params, timeout=(10, timeout))
    LAST_REQUEST = time.monotonic()
    response.raise_for_status()
    return response.content if raw else response.text


def submit_queries(
    records: list[dict[str, Any]], timeout: float, organism_taxid: int
) -> tuple[str, int]:
    fasta_queries = []
    for record in records:
        query_dna = record["antisense_guide_5to3"].upper().replace("U", "T")
        fasta_queries.append(
            f">siRNA_rank={record['rank']}|start={record['start_position_1based']}\n{query_dna}"
        )
    params = {
        "CMD": "Put",
        "PROGRAM": "blastn",
        "DATABASE": "refseq_rna",
        # NCBI's legacy qblast-compatible organism filter is supported by the
        # BLAST service although omitted from the Common URL API parameter table.
        "ENTREZ_QUERY": f"txid{organism_taxid}[ORGN]",
        "QUERY": "\n".join(fasta_queries),
        "WORD_SIZE": 7,
        "EXPECT": 1000,
        "FILTER": "F",
        "NUCL_REWARD": 1,
        "NUCL_PENALTY": -3,
        "GAPCOSTS": "5 2",
        "HITLIST_SIZE": 500,
        "SHORT_QUERY_ADJUST": "true",
    }
    response_text = blast_request(params, timeout)
    rid_match = re.search(r"\bRID\s*=\s*([A-Z0-9-]+)", response_text)
    rtoe_match = re.search(r"\bRTOE\s*=\s*(\d+)", response_text)
    if not rid_match:
        snippet = " ".join(response_text.split())[:400]
        raise RuntimeError(f"NCBI BLAST did not return a request ID: {snippet}")
    return rid_match.group(1), int(rtoe_match.group(1)) if rtoe_match else 10


def wait_until_ready(rid: str, deadline: float, timeout: float) -> tuple[bool, str]:
    last_poll = 0.0
    while time.monotonic() < deadline:
        wait = MIN_RID_POLL_INTERVAL_SECONDS - (time.monotonic() - last_poll)
        if last_poll and wait > 0:
            time.sleep(min(wait, max(0.0, deadline - time.monotonic())))
        if time.monotonic() >= deadline:
            break
        remaining = max(1.0, deadline - time.monotonic())
        response_text = blast_request(
            {"CMD": "Get", "RID": rid, "FORMAT_OBJECT": "SearchInfo"},
            min(timeout, remaining),
        )
        last_poll = time.monotonic()
        if "Status=READY" in response_text:
            return True, response_text
        if "Status=FAILED" in response_text or "Status=UNKNOWN" in response_text:
            return False, response_text
        if "Status=WAITING" not in response_text:
            return False, response_text
    return False, "Timed out waiting for NCBI BLAST to finish."


def fetch_xml(rid: str, timeout: float) -> list[str]:
    payload = blast_request(
        {"CMD": "Get", "RID": rid, "FORMAT_TYPE": "XML2"}, timeout, raw=True
    )
    assert isinstance(payload, bytes)
    stream = BytesIO(payload)
    if zipfile.is_zipfile(stream):
        stream.seek(0)
        with zipfile.ZipFile(stream) as archive:
            documents = [
                archive.read(name).decode("utf-8-sig", errors="replace")
                for name in archive.namelist()
                if name.lower().endswith((".xml", ".xml2"))
            ]
        # XML2 batch downloads contain a small XInclude manifest plus one
        # complete result document per query. Parse the included documents;
        # the manifest itself is not a BLAST result and may be malformed.
        documents = [document for document in documents if "<xi:include" not in document]
        if not documents:
            raise RuntimeError("NCBI returned a ZIP archive without XML result files.")
        return documents
    return [payload.decode("utf-8-sig", errors="replace")]


def parse_iterations(xml_text: str | list[str]) -> dict[int, list[dict[str, Any]]]:
    if isinstance(xml_text, list):
        merged: dict[int, list[dict[str, Any]]] = {}
        for document in xml_text:
            for rank, hits in parse_iterations(document).items():
                merged.setdefault(rank, []).extend(hits)
        return {
            rank: sorted(
                hits,
                key=lambda hit: (
                    -hit["max_contiguous_exact_nt"],
                    -hit["total_exact_match_nt"],
                    -hit["query_coverage_percent"],
                    hit["evalue"],
                ),
            )
            for rank, hits in merged.items()
        }
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as exc:
        raise RuntimeError(
            f"NCBI BLAST XML2 response could not be parsed ({exc}); "
            f"response prefix={xml_text[:500]!r}"
        ) from exc
    for element in root.iter():
        if isinstance(element.tag, str) and element.tag.startswith("{"):
            element.tag = element.tag.split("}", 1)[1]
    results: dict[int, list[dict[str, Any]]] = {}
    tag_name = lambda element: str(element.tag).rsplit("}", 1)[-1].lower()
    output_blocks = [element for element in root.iter() if tag_name(element) == "blastoutput2"]
    if tag_name(root) == "blastoutput2":
        output_blocks = [root]

    def text_value(element: ET.Element, name: str, default: str = "") -> str:
        for child in element.iter():
            if tag_name(child) == name.lower():
                return child.text or default
        return default

    for output_block in output_blocks:
        search_nodes = [
            element
            for element in output_block.iter()
            if tag_name(element) == "search"
            and any(tag_name(child) == "query-title" for child in list(element))
        ]
        for search in search_nodes:
            query_def = text_value(search, "query-title")
            rank_match = re.search(r"siRNA_rank=(\d+)", query_def)
            if not rank_match:
                continue
            rank = int(rank_match.group(1))
            query_length = int(text_value(search, "query-len", "19"))
            hits: list[dict[str, Any]] = []
            for hit in (element for element in search.iter() if tag_name(element) == "hit"):
                descriptions = [element for element in hit.iter() if tag_name(element) == "hitdescr"]
                description = descriptions[0] if descriptions else None
                accession = text_value(description, "accession") if description is not None else ""
                hit_id = text_value(description, "id") if description is not None else ""
                title = text_value(description, "title") if description is not None else ""
                scientific_name = text_value(description, "sciname") if description is not None else ""
                taxid = text_value(description, "taxid") if description is not None else ""
                for hsp in (element for element in hit.iter() if tag_name(element) == "hsp"):
                    aligned_length = int(text_value(hsp, "align-len", "0"))
                    identities = int(text_value(hsp, "identity", "0"))
                    query_from = int(text_value(hsp, "query-from", "0"))
                    query_to = int(text_value(hsp, "query-to", "0"))
                    query_coverage = 100.0 * abs(query_to - query_from + 1) / max(query_length, 1)
                    query_aligned = text_value(hsp, "qseq")
                    hit_aligned = text_value(hsp, "hseq")
                    exact_run = 0
                    longest_exact_run = 0
                    for query_base, hit_base in zip(query_aligned.upper(), hit_aligned.upper()):
                        if query_base == hit_base and query_base not in "-N":
                            exact_run += 1
                            longest_exact_run = max(longest_exact_run, exact_run)
                        else:
                            exact_run = 0
                    hits.append(
                        {
                            "hit_accession": accession or hit_id,
                            "hit_title": title,
                            "hit_scientific_name": scientific_name,
                            "hit_taxonomy_id": taxid,
                            "percent_identity": round(100.0 * identities / max(aligned_length, 1), 2),
                            "query_coverage_percent": round(query_coverage, 2),
                            "aligned_length_nt": aligned_length,
                            "max_contiguous_exact_nt": longest_exact_run,
                            "total_exact_match_nt": identities,
                            "evalue": float(text_value(hsp, "evalue", "inf")),
                            "hit_start": int(text_value(hsp, "hit-from", "0")),
                            "hit_end": int(text_value(hsp, "hit-to", "0")),
                            "high_identity_warning": bool(identities >= 16 and query_coverage >= 80.0),
                        }
                    )
            results[rank] = sorted(
                hits,
                key=lambda hit: (
                    -hit["max_contiguous_exact_nt"],
                    -hit["total_exact_match_nt"],
                    -hit["query_coverage_percent"],
                    hit["evalue"],
                ),
            )
    return results


def gene_symbol_from_title(title: str) -> str:
    """Extract the conventional gene symbol shown in RefSeq hit descriptions."""
    match = re.search(r"\(([A-Za-z][A-Za-z0-9_.-]{1,30})\)(?:,|\s|$)", title)
    if match:
        return match.group(1).upper()
    match = re.search(r"\bgene[:= ]+([A-Za-z][A-Za-z0-9_.-]{1,30})", title, re.IGNORECASE)
    return match.group(1).upper() if match else "未注释"


def best_offtarget_hit(hits: list[dict[str, Any]]) -> dict[str, Any] | None:
    human_hits = [
        hit for hit in hits
        if hit.get("hit_scientific_name", "") == "Homo sapiens"
        and gene_symbol_from_title(hit.get("hit_title", "")) != "RRM2"
    ]
    return human_hits[0] if human_hits else None


def main() -> int:
    parser = argparse.ArgumentParser(
        description="BLASTn-check selected siRNA guides against Homo sapiens RefSeq RNA."
    )
    parser.add_argument("--input", default="top10_cds_conserved.csv", help="Selected candidate CSV")
    parser.add_argument("--output", default="blast_top5_summary.csv", help="Summary CSV")
    parser.add_argument("--top-n", type=int, default=5, help="Number of top rows to query")
    parser.add_argument("--organism-taxid", type=int, default=9606, help="NCBI taxonomy ID filter")
    parser.add_argument("--rid", default="", help="Reuse an existing NCBI request ID instead of submitting")
    parser.add_argument("--max-wall-minutes", type=float, default=20.0)
    parser.add_argument("--http-timeout-seconds", type=float, default=30.0)
    parser.add_argument("--poll-timeout-seconds", type=float, default=240.0)
    args = parser.parse_args()

    input_path = Path(args.input)
    if not input_path.is_absolute():
        input_path = ROOT / input_path
    output_path = Path(args.output)
    if not output_path.is_absolute():
        output_path = ROOT / output_path
    if not input_path.exists():
        print(f"找不到输入文件：{input_path}。请先运行 run_analysis.py。", file=sys.stderr)
        return 2

    table = pd.read_csv(input_path).head(max(1, args.top_n))
    required = {"rank", "antisense_guide_5to3"}
    if not required.issubset(table.columns):
        print(f"CSV缺少必需列：{', '.join(sorted(required - set(table.columns)))}", file=sys.stderr)
        return 2

    queries = [
        {
            "rank": int(candidate["rank"]),
            "start_position_1based": int(candidate.get("start_position_1based", 0)),
            "antisense_guide_5to3": str(candidate["antisense_guide_5to3"]),
        }
        for _, candidate in table.iterrows()
    ]
    run_deadline = time.monotonic() + args.max_wall_minutes * 60
    all_rows: list[dict[str, Any]] = []
    try:
        if args.rid:
            rid, rtoe = args.rid, 0
        else:
            rid, rtoe = submit_queries(queries, args.http_timeout_seconds, args.organism_taxid)
        job_deadline = min(run_deadline, time.monotonic() + args.poll_timeout_seconds)
        if not args.rid:
            initial_wait = max(MIN_RID_POLL_INTERVAL_SECONDS, float(rtoe))
            time.sleep(min(initial_wait, max(0.0, job_deadline - time.monotonic())))
        ready, status_text = wait_until_ready(rid, job_deadline, args.http_timeout_seconds)
        if not ready:
            for query in queries:
                all_rows.append({**query, "rid": rid, "status": "timeout_or_failed", "details": status_text[:500]})
        elif "ThereAreHits=no" in status_text:
            for query in queries:
                all_rows.append({**query, "rid": rid, "status": "no_hits"})
        else:
            result_xml = fetch_xml(rid, args.http_timeout_seconds)
            parsed = parse_iterations(result_xml)
            for query in queries:
                hits = parsed.get(query["rank"], [])
                best = best_offtarget_hit(hits)
                if best is None:
                    all_rows.append(
                        {
                            **query,
                            "rid": rid,
                            "status": "no_non_RRM2_human_hit_in_returned_hits",
                            "max_contiguous_exact_nt": 0,
                            "total_exact_match_nt": 0,
                            "offtarget_gene": "无（返回命中中未见非RRM2人源命中）",
                            "hit_accession": "",
                            "hit_title": "",
                            "query_coverage_percent": 0.0,
                            "percent_identity": 0.0,
                            "evalue": "",
                        }
                    )
                else:
                    all_rows.append(
                        {
                            **query,
                            "rid": rid,
                            "status": "completed",
                            "offtarget_gene": gene_symbol_from_title(best["hit_title"]),
                            **best,
                        }
                    )
            print(f"Top {len(queries)} 合并BLAST完成（RID {rid}）", flush=True)
    except Exception as exc:
        all_rows.extend(
            {**query, "status": "error", "details": str(exc)[:500]} for query in queries
        )
        print(f"NCBI BLAST出错：{exc}", file=sys.stderr, flush=True)

    pd.DataFrame(all_rows).to_csv(output_path, index=False, encoding="utf-8-sig")
    print(f"BLAST结果已保存到：{output_path}")
    print("结果只保留Homo sapiens RefSeq RNA中的非RRM2最高匹配；短序列BLAST用于初筛，需人工复核。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
