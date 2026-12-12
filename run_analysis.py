#!/usr/bin/env python3
"""Download RefSeq mRNAs and run a transparent first-pass siRNA design workflow."""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
from datetime import datetime, timezone
from io import StringIO
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import requests
import seaborn as sns
from Bio import SeqIO
from matplotlib import font_manager


# Change this line to use a different target gene. The mouse symbol is inferred
# by capitalizing the first letter unless MOUSE_GENE_SYMBOL is set explicitly.
GENE_SYMBOL = "RRM2"
MOUSE_GENE_SYMBOL: str | None = None

ROOT = Path(__file__).resolve().parent
NCBI_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
REQUEST_INTERVAL_SECONDS = 0.40  # NCBI E-utilities: stay below 3 requests/second.
WINDOW_LENGTH = 19
MIN_START_DISTANCE_NT = 25
GC_MIN_PERCENT = 30.0
GC_MAX_PERCENT = 52.0
IMMUNE_MOTIFS = ("UGUGU", "GUCCUUCAA")
SPECIES = {
    "human": {"name": "Homo sapiens", "taxid": 9606, "fasta": "human_target.fasta"},
    "mouse": {"name": "Mus musculus", "taxid": 10090, "fasta": "mouse_target.fasta"},
}

SESSION = requests.Session()
SESSION.headers.update(
    {"User-Agent": "RRM2-siRNA-design-workflow/1.0 (NCBI E-utilities; contact: see NCBI_EMAIL)"}
)
if email := __import__("os").environ.get("NCBI_EMAIL"):
    SESSION.headers["User-Agent"] += f"; {email}"
LAST_NCBI_REQUEST = 0.0

RNA_COMPLEMENT = str.maketrans({"A": "U", "C": "G", "G": "C", "U": "A"})


def ncbi_get(endpoint: str, params: dict[str, Any], *, expect_json: bool = True) -> Any:
    """Call E-utilities with a global rate limit, timeout, and bounded retries."""
    global LAST_NCBI_REQUEST
    url = f"{NCBI_BASE}/{endpoint}"
    request_params = {"tool": "rrm2_sirna_design_workflow", **params}
    if email := __import__("os").environ.get("NCBI_EMAIL"):
        request_params["email"] = email

    for attempt in range(4):
        wait = REQUEST_INTERVAL_SECONDS - (time.monotonic() - LAST_NCBI_REQUEST)
        if wait > 0:
            time.sleep(wait)
        try:
            response = SESSION.get(url, params=request_params, timeout=(10, 45))
            LAST_NCBI_REQUEST = time.monotonic()
            if response.status_code == 429 or response.status_code >= 500:
                response.raise_for_status()
            response.raise_for_status()
            return response.json() if expect_json else response.text
        except (requests.RequestException, ValueError) as exc:
            if attempt == 3:
                raise RuntimeError(f"NCBI request failed after 4 attempts: {url}: {exc}") from exc
            time.sleep(min(2**attempt, 8))
    raise RuntimeError("NCBI request retries exhausted")


def normalize_symbol(value: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", value.upper())


def find_gene_record(symbol: str, organism: dict[str, Any]) -> tuple[str, dict[str, Any]]:
    terms = [
        f'{symbol}[Gene Name] AND {organism["taxid"]}[Taxonomy ID]',
        f'{symbol}[All Fields] AND {organism["taxid"]}[Taxonomy ID]',
    ]
    for term in terms:
        result = ncbi_get(
            "esearch.fcgi",
            {"db": "gene", "term": term, "retmode": "json", "retmax": 10},
        )["esearchresult"]
        ids = result.get("idlist", [])
        if not ids:
            continue
        summary = ncbi_get(
            "esummary.fcgi", {"db": "gene", "id": ",".join(ids), "retmode": "json"}
        )["result"]
        exact: list[tuple[str, dict[str, Any]]] = []
        for gene_id in ids:
            record = summary.get(gene_id, {})
            record_symbol = str(record.get("name", ""))
            taxname = str(record.get("organism", {}).get("scientificname", ""))
            if normalize_symbol(record_symbol) == normalize_symbol(symbol) and taxname == organism["name"]:
                exact.append((gene_id, record))
        if exact:
            return exact[0]
    raise RuntimeError(
        f"NCBI Gene search found no exact {symbol} record for {organism['name']} "
        f"(Taxonomy ID {organism['taxid']}). Check the gene symbol and internet connection."
    )


def linked_nucleotide_ids(gene_id: str) -> list[str]:
    data = ncbi_get(
        "elink.fcgi",
        {
            "dbfrom": "gene",
            "db": "nuccore",
            "id": gene_id,
            "linkname": "gene_nuccore_refseqrna",
            "retmode": "json",
        },
    )
    ids: list[str] = []
    for link_set in data.get("linksets", []):
        for link_db in link_set.get("linksetdbs", []):
            # ELink JSON represents each linked UID as a string, not an object.
            ids.extend(str(link) for link in link_db.get("links", []))
    return list(dict.fromkeys(ids))


def nucleotide_summaries(ids: list[str]) -> dict[str, dict[str, Any]]:
    summaries: dict[str, dict[str, Any]] = {}
    # ESummary accepts a comma-separated ID list; chunk to keep URLs manageable.
    for offset in range(0, len(ids), 150):
        chunk = ids[offset : offset + 150]
        data = ncbi_get(
            "esummary.fcgi",
            {"db": "nuccore", "id": ",".join(chunk), "retmode": "json"},
        )["result"]
        for uid in data.get("uids", []):
            summaries[str(uid)] = data.get(str(uid), {})
    return summaries


def find_mane_accessions(candidates: list[tuple[str, dict[str, Any]]]) -> set[str]:
    """Read GenBank KEYWORDS for linked NM_ records; ESummary omits this tag."""
    candidate_ids = [uid for uid, _ in candidates[:100]]
    if not candidate_ids:
        return set()
    flatfile = ncbi_get(
        "efetch.fcgi",
        {
            "db": "nuccore",
            "id": ",".join(candidate_ids),
            "rettype": "gb",
            "retmode": "text",
        },
        expect_json=False,
    )
    mane: set[str] = set()
    for record in SeqIO.parse(StringIO(flatfile), "genbank"):
        keywords = " ".join(record.annotations.get("keywords", [])).lower()
        if "mane select" in keywords:
            mane.add(record.id)
    return mane


def transcript_priority(
    record: dict[str, Any], mane_accessions: set[str] | None = None
) -> tuple[int, str]:
    accession = str(record.get("accessionversion", record.get("caption", "")))
    title = str(record.get("title", ""))
    metadata = json.dumps(record, ensure_ascii=False).lower()
    if not accession.startswith("NM_"):
        return (99, accession)
    if accession in (mane_accessions or set()) or "mane select" in metadata:
        rank = 0
    elif re.search(r"transcript\s+variant\s+1\b", title, flags=re.IGNORECASE):
        rank = 1
    elif not re.search(r"transcript\s+variant\s+\d+\b", title, flags=re.IGNORECASE):
        rank = 2
    else:
        rank = 3
    return (rank, accession)


def choose_reference_transcript(
    gene_symbol: str, organism: dict[str, Any]
) -> tuple[str, str, str, dict[str, Any]]:
    gene_id, gene_record = find_gene_record(gene_symbol, organism)
    ids = linked_nucleotide_ids(gene_id)
    if not ids:
        # The search fallback is still restricted to RefSeq mRNA records.
        term = (
            f'{gene_symbol}[Gene Name] AND {organism["taxid"]}[Taxonomy ID] '
            "AND refseq[filter] AND biomol_mRNA[PROP]"
        )
        result = ncbi_get(
            "esearch.fcgi",
            {"db": "nuccore", "term": term, "retmode": "json", "retmax": 500},
        )["esearchresult"]
        ids = result.get("idlist", [])

    summaries = nucleotide_summaries(ids[:1500])
    candidates: list[tuple[str, dict[str, Any]]] = []
    for uid, record in summaries.items():
        accession = str(record.get("accessionversion", record.get("caption", "")))
        if accession.startswith("NM_"):
            candidates.append((uid, record))
    if not candidates:
        raise RuntimeError(
            f"No NM_ RefSeq mRNA was linked to {gene_symbol} in {organism['name']}. "
            "NCBI may have changed its links; inspect the E-utilities query in the script."
        )

    mane_accessions = find_mane_accessions(candidates)
    candidates.sort(key=lambda item: transcript_priority(item[1], mane_accessions))
    uid, selected = candidates[0]
    accession = str(selected.get("accessionversion", selected.get("caption", "")))
    title = str(selected.get("title", "")).strip()
    selection_rank = transcript_priority(selected, mane_accessions)[0]
    if selection_rank == 0:
        reason = "confirmed by NCBI RefSeq GenBank KEYWORDS MANE Select annotation"
    elif selection_rank == 1:
        reason = "preferred NCBI RefSeq transcript variant 1"
    elif len(candidates) == 1:
        reason = "only linked curated NM_ RefSeq mRNA"
    else:
        reason = "highest-ranked linked NM_ RefSeq mRNA; no MANE/variant 1 label was available"

    fasta_text = ncbi_get(
        "efetch.fcgi",
        {"db": "nuccore", "id": uid, "rettype": "fasta", "retmode": "text"},
        expect_json=False,
    )
    try:
        record = SeqIO.read(StringIO(fasta_text), "fasta")
    except Exception as exc:
        raise RuntimeError(f"Could not parse FASTA for {accession}: {exc}") from exc
    sequence = str(record.seq).upper().replace("U", "T")
    if not sequence or len(sequence) < WINDOW_LENGTH:
        raise RuntimeError(f"Downloaded {accession}, but its sequence is shorter than 19 nt.")

    fasta_path = ROOT / organism["fasta"]
    header = (
        f"{accession} {title} [organism={organism['name']}] "
        f"[gene={gene_symbol}] [taxid={organism['taxid']}]"
    )
    wrapped = "\n".join(sequence[i : i + 70] for i in range(0, len(sequence), 70))
    fasta_path.write_text(f">{header}\n{wrapped}\n", encoding="utf-8")

    metadata = {
        "gene_id": gene_id,
        "gene_symbol": gene_symbol,
        "gene_description": gene_record.get("description", ""),
        "organism": organism["name"],
        "taxonomy_id": organism["taxid"],
        "accession": accession,
        "transcript_title": title,
        "selection_reason": reason,
        "sequence_length_nt": len(sequence),
        "fasta_file": fasta_path.name,
    }
    return accession, title, sequence, metadata


def choose_transcript_variant(
    gene_symbol: str, organism: dict[str, Any], variant_number: int
) -> tuple[str, str, str, dict[str, Any]]:
    """Find a curated NM_ transcript explicitly labeled as the requested variant."""
    gene_id, gene_record = find_gene_record(gene_symbol, organism)
    ids = linked_nucleotide_ids(gene_id)
    summaries = nucleotide_summaries(ids[:1500])
    expression = re.compile(rf"transcript\s+variant\s+{variant_number}\b", re.IGNORECASE)
    candidates = [
        (uid, record)
        for uid, record in summaries.items()
        if str(record.get("accessionversion", record.get("caption", ""))).startswith("NM_")
        and expression.search(str(record.get("title", "")))
    ]
    if not candidates:
        raise RuntimeError(
            f"Could not find an NM_ RefSeq transcript variant {variant_number} for "
            f"{gene_symbol} in {organism['name']}."
        )
    candidates.sort(key=lambda item: str(item[1].get("accessionversion", "")))
    uid, selected = candidates[0]
    accession = str(selected.get("accessionversion", selected.get("caption", "")))
    title = str(selected.get("title", "")).strip()
    fasta_text = ncbi_get(
        "efetch.fcgi",
        {"db": "nuccore", "id": uid, "rettype": "fasta", "retmode": "text"},
        expect_json=False,
    )
    record = SeqIO.read(StringIO(fasta_text), "fasta")
    sequence = str(record.seq).upper().replace("U", "T")
    if len(sequence) < WINDOW_LENGTH:
        raise RuntimeError(f"Downloaded {accession}, but its sequence is shorter than 19 nt.")
    fasta_path = ROOT / "human_variant1.fasta"
    header = f"{accession} {title} [organism={organism['name']}] [gene={gene_symbol}] [taxid={organism['taxid']}]"
    wrapped = "\n".join(sequence[i : i + 70] for i in range(0, len(sequence), 70))
    fasta_path.write_text(f">{header}\n{wrapped}\n", encoding="utf-8")
    metadata = {
        "gene_id": gene_id,
        "gene_symbol": gene_symbol,
        "gene_description": gene_record.get("description", ""),
        "organism": organism["name"],
        "taxonomy_id": organism["taxid"],
        "accession": accession,
        "transcript_title": title,
        "selection_reason": f"preferred curated NM_ transcript variant {variant_number}",
        "sequence_length_nt": len(sequence),
        "fasta_file": fasta_path.name,
    }
    return accession, title, sequence, metadata


def fetch_genbank_record(accession: str, output_path: Path) -> Any:
    """Download and parse the annotated GenBank flatfile for one RefSeq mRNA."""
    flatfile = ncbi_get(
        "efetch.fcgi",
        {"db": "nuccore", "id": accession, "rettype": "gb", "retmode": "text"},
        expect_json=False,
    )
    if not flatfile.lstrip().startswith("LOCUS"):
        raise RuntimeError(f"NCBI did not return a GenBank flatfile for {accession}.")
    output_path.write_text(flatfile, encoding="utf-8")
    record = SeqIO.read(StringIO(flatfile), "genbank")
    if not record.id.startswith(accession.split(".")[0]):
        raise RuntimeError(f"GenBank returned {record.id}, expected {accession}.")
    return record


def get_cds_coordinates(record: Any) -> tuple[int, int]:
    """Return the CDS as zero-based, half-open transcript coordinates."""
    cds_features = [feature for feature in record.features if feature.type == "CDS"]
    if len(cds_features) != 1:
        raise RuntimeError(f"Expected one CDS feature in {record.id}; found {len(cds_features)}.")
    location = cds_features[0].location
    start0, end0 = int(location.start), int(location.end)
    if start0 < 0 or end0 <= start0 or end0 > len(record.seq):
        raise RuntimeError(f"Invalid CDS coordinates {start0}..{end0} in {record.id}.")
    return start0, end0


def read_fasta(path: Path) -> tuple[str, str]:
    record = SeqIO.read(str(path), "fasta")
    return str(record.seq).upper().replace("U", "T"), record.description


def reverse_complement_rna(sequence: str) -> str:
    return sequence.translate(RNA_COMPLEMENT)[::-1]


def longest_hairpin_stem(sequence: str, min_loop: int = 3, max_loop: int = 9) -> int:
    """Return a small, deliberately simple Watson-Crick intramolecular stem estimate."""
    dna = sequence.replace("U", "T")
    complement = str.maketrans({"A": "T", "T": "A", "C": "G", "G": "C"})
    best = 0
    n = len(dna)
    for left in range(n):
        for right in range(left + min_loop + 1, n):
            loop_size = right - left - 1
            if not min_loop <= loop_size <= max_loop:
                continue
            stem = 0
            while left + stem < right - stem:
                if dna[left + stem] not in "ATCG" or dna[right - stem] not in "ATCG":
                    break
                if dna[left + stem] != dna[right - stem].translate(complement):
                    break
                stem += 1
            best = max(best, stem)
    return best


def best_mouse_match(candidate_dna: str, mouse_dna: str) -> tuple[int, int]:
    if len(mouse_dna) < len(candidate_dna):
        return len(candidate_dna), 1
    best_mismatches = len(candidate_dna) + 1
    best_start = 1
    for start in range(len(mouse_dna) - len(candidate_dna) + 1):
        window = mouse_dna[start : start + len(candidate_dna)]
        mismatches = sum(a != b for a, b in zip(candidate_dna, window))
        if mismatches < best_mismatches:
            best_mismatches = mismatches
            best_start = start + 1
            if mismatches == 0:
                break
    return best_mismatches, best_start


def max_homopolymer_run(sequence: str) -> int:
    return max((len(match.group(0)) for match in re.finditer(r"(A+|C+|G+|U+)", sequence)), default=0)


def longest_gc_run(sequence: str) -> int:
    return max((len(match.group(0)) for match in re.finditer(r"[GC]+", sequence)), default=0)


def candidate_metrics(start0: int, sense_dna: str, mouse_dna: str) -> dict[str, Any]:
    sense_rna = sense_dna.replace("T", "U")
    guide = reverse_complement_rna(sense_rna)
    gc_count = sense_rna.count("G") + sense_rna.count("C")
    gc_percent = 100.0 * gc_count / WINDOW_LENGTH
    canonical = all(base in "ACGT" for base in sense_dna)
    homopolymer = max_homopolymer_run(sense_rna)
    motifs_found = sorted(
        {
            motif
            for motif in IMMUNE_MOTIFS
            if motif in sense_rna or motif in guide
        }
    )
    stem = longest_hairpin_stem(sense_rna)
    mouse_mismatches, mouse_start = best_mouse_match(sense_dna, mouse_dna)
    exact_mouse = mouse_mismatches == 0
    mouse_best_window = mouse_dna[mouse_start - 1 : mouse_start - 1 + WINDOW_LENGTH]
    mismatch_sense_positions = [
        index + 1
        for index, (human_base, mouse_base) in enumerate(zip(sense_dna, mouse_best_window))
        if human_base != mouse_base
    ]
    mismatch_guide_positions = sorted(WINDOW_LENGTH - position + 1 for position in mismatch_sense_positions)
    one_nonseed_mouse_mismatch = (
        mouse_mismatches == 1
        and len(mismatch_guide_positions) == 1
        and mismatch_guide_positions[0] not in range(2, 9)
    )

    guide_seed = guide[1:8]
    seed_gc = 100.0 * (guide_seed.count("G") + guide_seed.count("C")) / 7
    if seed_gc >= 71.4:
        seed_risk = "高警示（GC≥5/7）"
    elif seed_gc >= 57.1:
        seed_risk = "中等提示（GC≥4/7）"
    elif seed_gc <= 14.3:
        seed_risk = "低GC提示（GC≤1/7）"
    else:
        seed_risk = "无GC高警示"

    guide_au_first4 = sum(base in "AU" for base in guide[:4]) / 4
    guide_au_last4 = sum(base in "AU" for base in guide[-4:]) / 4
    asymmetry_score = 50 + 50 * (guide_au_first4 - guide_au_last4)
    gc_pass = canonical and GC_MIN_PERCENT <= gc_percent <= GC_MAX_PERCENT
    homopolymer_pass = homopolymer < 4
    immune_pass = not motifs_found
    primary_filter_pass = canonical and gc_pass and homopolymer_pass and immune_pass

    sense_au_15_19 = sum(base in "AU" for base in sense_rna[14:19])
    reynolds_rules = [
        gc_pass,
        sense_au_15_19 >= 3,
        homopolymer_pass and stem < 4,
        len(sense_rna) >= 19 and sense_rna[2] == "A",
        len(sense_rna) >= 19 and sense_rna[9] == "U",
        len(sense_rna) >= 19 and sense_rna[12] != "G",
        len(sense_rna) >= 19 and sense_rna[18] == "A",
        len(sense_rna) >= 19 and sense_rna[18] in "AU",
    ]
    reynolds_score = 100.0 * sum(reynolds_rules) / len(reynolds_rules)

    guide_au_1_7 = sum(base in "AU" for base in guide[:7])
    ui_tei_rules = [
        len(guide) >= 1 and guide[0] in "AU",
        len(sense_rna) >= 1 and sense_rna[0] in "GC",
        guide_au_1_7 >= 5,
        longest_gc_run(sense_rna) <= 9,
    ]
    ui_tei_score = 100.0 * sum(ui_tei_rules) / len(ui_tei_rules)
    gc_score = max(0.0, 100.0 - 5.0 * abs(gc_percent - 41.0))
    structure_score = max(0.0, 100.0 - 15.0 * max(0, stem - 3))
    penalty = (8.0 if not homopolymer_pass else 0.0) + 15.0 * len(motifs_found)
    overall_score = max(
        0.0,
        min(
            100.0,
            0.30 * gc_score
            + 0.25 * asymmetry_score
            + 0.20 * reynolds_score
            + 0.15 * ui_tei_score
            + 0.10 * structure_score
            - penalty,
        ),
    )

    conservation = (
        "人鼠完全保守"
        if exact_mouse
        else f"不完全保守（最少错配{mouse_mismatches}/19）"
    )
    return {
        "start_position_1based": start0 + 1,
        "end_position_1based": start0 + WINDOW_LENGTH,
        "sense_5to3": sense_rna,
        "antisense_guide_5to3": guide,
        "overhang_recommendation": "每条链3′端可加dTdT（或UU）；本列序列不含悬垂",
        "GC_percent": round(gc_percent, 2),
        "GC_in_30_52_percent": bool(gc_pass),
        "thermodynamic_asymmetry_score": round(asymmetry_score, 2),
        "guide_5prime_AU_fraction_first4": round(guide_au_first4, 2),
        "guide_3prime_AU_fraction_last4": round(guide_au_last4, 2),
        "favorable_guide_5prime_asymmetry": guide_au_first4 > guide_au_last4,
        "homopolymer_run_max": homopolymer,
        "homopolymer_filter_pass": bool(homopolymer_pass),
        "immune_motifs_found": ";".join(motifs_found),
        "immune_motif_filter_pass": bool(immune_pass),
        "longest_internal_stem_estimate": stem,
        "secondary_structure_score": round(structure_score, 2),
        "Reynolds_rules_passed_out_of_8": int(sum(reynolds_rules)),
        "Reynolds_rule_score": round(reynolds_score, 2),
        "Ui_Tei_Class_Ia_rules_passed_out_of_4": int(sum(ui_tei_rules)),
        "Ui_Tei_rule_score": round(ui_tei_score, 2),
        "seed_region_guide_2to8": guide_seed,
        "seed_GC_percent": round(seed_gc, 2),
        "seed_risk_warning": seed_risk,
        "mouse_conservation": conservation,
        "mouse_exactly_conserved": bool(exact_mouse),
        "mouse_minimum_mismatches": mouse_mismatches,
        "mouse_best_match_start_1based": mouse_start,
        "mouse_mismatch_guide_positions": ";".join(map(str, mismatch_guide_positions)),
        "mouse_one_nonseed_mismatch_eligible": bool(one_nonseed_mouse_mismatch),
        "primary_filters_pass": bool(primary_filter_pass),
        "overall_score": round(overall_score, 2),
    }


def build_candidates(human_dna: str, mouse_dna: str) -> tuple[pd.DataFrame, list[tuple[str, int]]]:
    rows = [
        candidate_metrics(start, human_dna[start : start + WINDOW_LENGTH], mouse_dna)
        for start in range(len(human_dna) - WINDOW_LENGTH + 1)
    ]
    if not rows:
        raise RuntimeError("Human RefSeq mRNA is shorter than the selected 19 nt window.")
    candidates = pd.DataFrame(rows)
    canonical_count = sum(
        all(base in "ACGT" for base in human_dna[start : start + WINDOW_LENGTH])
        for start in range(len(human_dna) - WINDOW_LENGTH + 1)
    )
    gc_count = int(candidates["GC_in_30_52_percent"].sum())
    homopolymer_count = int(
        (candidates["GC_in_30_52_percent"] & candidates["homopolymer_filter_pass"]).sum()
    )
    motif_count = int(candidates["primary_filters_pass"].sum())
    funnel = [
        ("全部19 nt窗口", len(candidates)),
        ("只含A/C/G/T", canonical_count),
        ("GC 30%–52%", gc_count),
        ("无连续4个同碱基", homopolymer_count),
        ("无指定免疫刺激基序", motif_count),
    ]
    return candidates, funnel


def annotate_candidate_context(
    candidates: pd.DataFrame,
    cds_start0: int,
    cds_end0: int,
    human_variant1_dna: str,
) -> pd.DataFrame:
    """Annotate each complete 19-nt window against CDS and transcript variant 1."""
    regions: list[str] = []
    avoids_start_window: list[bool] = []
    covers_variant1: list[bool] = []
    start_window_end0 = cds_start0 + 75
    for _, row in candidates.iterrows():
        start0 = int(row["start_position_1based"]) - 1
        end0 = start0 + WINDOW_LENGTH
        if end0 <= cds_start0:
            region = "5′UTR"
        elif start0 >= cds_end0:
            region = "3′UTR"
        elif start0 >= cds_start0 and end0 <= cds_end0:
            region = "CDS"
        elif start0 < cds_start0 and end0 > cds_end0:
            region = "跨区（5′UTR/CDS/3′UTR）"
        elif start0 < cds_start0:
            region = "跨区（5′UTR/CDS）"
        else:
            region = "跨区（CDS/3′UTR）"
        regions.append(region)
        avoids_start_window.append(not (start0 < start_window_end0 and end0 > cds_start0))
        covers_variant1.append(str(row["sense_5to3"]).replace("U", "T") in human_variant1_dna)
    annotated = candidates.copy()
    annotated["region"] = regions
    annotated["avoids_start_codon_after_first_75nt"] = avoids_start_window
    annotated["covers_both_isoforms"] = covers_variant1
    return annotated


def ranked_candidates(frame: pd.DataFrame) -> pd.DataFrame:
    return frame.sort_values(
        ["overall_score", "start_position_1based"], ascending=[False, True]
    ).copy()


def pick_nonoverlapping(frame: pd.DataFrame, limit: int = 10) -> pd.DataFrame:
    """Greedily retain score-ranked starts separated by at least 25 nt."""
    selected_indices: list[Any] = []
    selected_starts: list[int] = []
    for index, row in ranked_candidates(frame).iterrows():
        start = int(row["start_position_1based"])
        if all(abs(start - existing) >= MIN_START_DISTANCE_NT for existing in selected_starts):
            selected_indices.append(index)
            selected_starts.append(start)
            if len(selected_indices) >= limit:
                break
    return frame.loc[selected_indices].copy().reset_index(drop=True)


def build_cds_shortlists(candidates: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, int]]:
    eligible = candidates[
        candidates["primary_filters_pass"]
        & candidates["covers_both_isoforms"]
        & candidates["region"].eq("CDS")
    ].copy()
    human_top = pick_nonoverlapping(eligible, 10)
    human_top["conserved_selection_basis"] = "双亚型人源CDS候选"

    exact_pool = eligible[eligible["mouse_exactly_conserved"]].copy()
    exact_selected = pick_nonoverlapping(exact_pool, 10)
    exact_selected["conserved_selection_basis"] = "人鼠完全保守"
    conserved_top = exact_selected.copy()
    fallback_added = 0
    if len(conserved_top) < 10:
        fallback_pool = eligible[
            ~eligible["mouse_exactly_conserved"]
            & eligible["mouse_one_nonseed_mismatch_eligible"]
        ].copy()
        used_starts = set(conserved_top["start_position_1based"].astype(int).tolist())
        extra_indices: list[Any] = []
        for index, row in ranked_candidates(fallback_pool).iterrows():
            start = int(row["start_position_1based"])
            if start in used_starts:
                continue
            if all(abs(start - chosen) >= MIN_START_DISTANCE_NT for chosen in used_starts):
                extra_indices.append(index)
                used_starts.add(start)
                if len(conserved_top) + len(extra_indices) >= 10:
                    break
        if extra_indices:
            extras = fallback_pool.loc[extra_indices].copy()
            extras["conserved_selection_basis"] = "单个非种子区错配补位（guide位置1或9–19）"
            conserved_top = pd.concat([conserved_top, extras], ignore_index=True)
            fallback_added = len(extras)
    conserved_top = ranked_candidates(conserved_top).reset_index(drop=True)
    for frame in (human_top, conserved_top):
        frame.insert(0, "rank", range(1, len(frame) + 1))
    counts = {
        "eligible_cds_dual_isoform": len(eligible),
        "eligible_exact_mouse_cds_dual_isoform": len(exact_pool),
        "exact_mouse_after_spacing": len(exact_selected),
        "conserved_fallback_added": fallback_added,
    }
    return human_top, conserved_top, counts


def save_funnel(funnel: list[tuple[str, int]], path: Path) -> None:
    sns.set_theme(style="whitegrid", context="talk")
    configure_chinese_font()
    fig, ax = plt.subplots(figsize=(10, 7))
    maximum = max(count for _, count in funnel) or 1
    center = 0.5
    n = len(funnel)
    colors = sns.color_palette("crest", n_colors=n)
    for index, ((label, count), color) in enumerate(zip(funnel, colors)):
        y_top = n - index - 0.12
        y_bottom = n - index - 0.88
        width_top = max(0.12, 0.84 * (count / maximum))
        next_count = funnel[index + 1][1] if index + 1 < n else count
        width_bottom = max(0.10, 0.84 * (next_count / maximum))
        polygon = plt.Polygon(
            [
                (center - width_top / 2, y_top),
                (center + width_top / 2, y_top),
                (center + width_bottom / 2, y_bottom),
                (center - width_bottom / 2, y_bottom),
            ],
            closed=True,
            facecolor=color,
            edgecolor="white",
            linewidth=2,
        )
        ax.add_patch(polygon)
        ax.text(
            center,
            (y_top + y_bottom) / 2,
            f"{label}   {count:,}",
            ha="center",
            va="center",
            color="white" if index < 3 else "#17212b",
            fontsize=12,
            fontweight="bold",
        )
    ax.set_xlim(0, 1)
    ax.set_ylim(0, n)
    ax.axis("off")
    ax.set_title(f"{GENE_SYMBOL} siRNA候选筛选漏斗", fontsize=18, pad=18)
    fig.text(
        0.5,
        0.025,
        "硬筛依次检查碱基完整性、GC范围、同碱基长串与指定免疫刺激基序；二级结构以评分扣分。",
        ha="center",
        fontsize=9,
        color="#45515d",
    )
    fig.tight_layout(rect=(0.02, 0.06, 0.98, 0.98))
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def save_score_plot(candidates: pd.DataFrame, top5_conserved: pd.DataFrame, path: Path) -> None:
    sns.set_theme(style="whitegrid", context="talk")
    configure_chinese_font()
    fig, ax = plt.subplots(figsize=(12, 8))
    hue_order = ["CDS", "UTR", "跨区"]
    plot_data = candidates.copy()
    plot_data["region_group"] = plot_data["region"].map(
        lambda value: "CDS" if value == "CDS" else ("UTR" if value in {"5′UTR", "3′UTR"} else "跨区")
    )
    sns.scatterplot(
        data=plot_data,
        x="GC_percent",
        y="overall_score",
        hue="region_group",
        hue_order=hue_order,
        palette={"CDS": "#167D8D", "UTR": "#D99A32", "跨区": "#8C77B5"},
        s=34,
        alpha=0.58,
        linewidth=0,
        ax=ax,
    )
    if not top5_conserved.empty:
        ax.scatter(
            top5_conserved["GC_percent"],
            top5_conserved["overall_score"],
            s=280,
            marker="*",
            facecolors="#F5C542",
            edgecolors="#17212b",
            linewidths=1.2,
            label="保守榜Top 5（含注明的错配补位）",
            zorder=6,
        )
    for rank, (_, row) in enumerate(top5_conserved.iterrows(), start=1):
        label_offsets = [(-22, 19), (12, 18), (24, 4), (12, -19), (-23, -14)]
        ax.annotate(
            f"R{rank}",
            (row["GC_percent"], row["overall_score"]),
            xytext=label_offsets[(rank - 1) % len(label_offsets)],
            textcoords="offset points",
            fontsize=9,
            fontweight="bold",
            color="#17212b",
            bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": "#17212b", "alpha": 0.95},
            arrowprops={"arrowstyle": "-", "color": "#66727e", "linewidth": 0.7},
        )
    ax.axvspan(GC_MIN_PERCENT, GC_MAX_PERCENT, color="#b9dccf", alpha=0.16, zorder=0)
    ax.set_xlabel("GC含量（%）")
    ax.set_ylabel("综合启发式得分（0–100）")
    ax.set_title(f"{GENE_SYMBOL} siRNA候选：CDS/UTR、GC含量与综合得分", fontsize=17, pad=14)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 103)
    ax.legend(title="转录本区域 / 推荐候选", frameon=True, fontsize=9, title_fontsize=10)
    ax.text(
        0.01,
        -0.16,
        "得分是排序用启发式，不等于敲低效率；种子区GC仅作序列预警。",
        transform=ax.transAxes,
        fontsize=9,
        color="#45515d",
    )
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def configure_chinese_font() -> None:
    """Use an installed CJK font when available so labels render on Windows."""
    candidates = [
        Path(r"C:\Windows\Fonts\NotoSansSC-VF.ttf"),
        Path(r"C:\Windows\Fonts\msyh.ttc"),
        Path(r"C:\Windows\Fonts\simhei.ttf"),
    ]
    for font_path in candidates:
        if not font_path.exists():
            continue
        try:
            font_manager.fontManager.addfont(str(font_path))
            font_name = font_manager.FontProperties(fname=str(font_path)).get_name()
            plt.rcParams["font.family"] = "sans-serif"
            plt.rcParams["font.sans-serif"] = [
                font_name,
                "Noto Sans SC",
                "Microsoft YaHei",
                "SimHei",
                "Arial Unicode MS",
                "DejaVu Sans",
            ]
            plt.rcParams["axes.unicode_minus"] = False
            return
        except (OSError, RuntimeError):
            continue


def write_sequence_report(metadata: dict[str, dict[str, Any]], output: Path) -> None:
    lines = [
        f"靶基因：{GENE_SYMBOL}",
        f"下载时间（UTC）：{datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S')}",
        "数据来源：NCBI Gene 与 RefSeq Nucleotide，经 E-utilities 检索。",
        "",
    ]
    for key in ("human", "human_variant1", "mouse"):
        record = metadata[key]
        label = {"human": "人（主参考转录本）", "human_variant1": "人（variant 1）", "mouse": "小鼠"}[key]
        lines.extend(
            [
                f"{label}（{record['organism']}）",
                f"  Gene ID：{record['gene_id']}",
                f"  RefSeq登录号：{record['accession']}",
                f"  转录本全名：{record['transcript_title']}",
                f"  序列长度：{record['sequence_length_nt']} nt",
                f"  选择依据：{record['selection_reason']}",
                f"  FASTA文件：{record['fasta_file']}",
                "",
            ]
        )
    cds = metadata["human_cds"]
    lines.extend(
        [
            f"人主参考转录本 CDS：{cds['start_1based']}–{cds['end_1based']} nt（GenBank 注释坐标，含端点）",
            f"GenBank 注释文件：{cds['genbank_file']}",
            "",
            "说明：下载记录会随RefSeq版本更新而变化。每次运行都会重新从NCBI选择并记录登录号。",
            "siRNA分数、发夹简化估计及种子区GC提示仅用于初筛，不替代实验验证或全转录组脱靶分析。",
        ]
    )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def choose_mouse_symbol() -> str:
    return MOUSE_GENE_SYMBOL or GENE_SYMBOL[:1].upper() + GENE_SYMBOL[1:].lower()


def main() -> int:
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            try:
                stream.reconfigure(encoding="utf-8", errors="replace")
            except (OSError, ValueError):
                pass
    parser = argparse.ArgumentParser(description="Download RRM2 RefSeq sequences and design siRNA candidates.")
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Skip NCBI; analyze existing human_target.fasta and mouse_target.fasta files.",
    )
    args = parser.parse_args()
    ROOT.mkdir(parents=True, exist_ok=True)

    metadata: dict[str, dict[str, Any]] = {}
    if not args.offline:
        for key, symbol in (("human", GENE_SYMBOL), ("mouse", choose_mouse_symbol())):
            organism = SPECIES[key]
            print(f"正在从NCBI检索 {organism['name']} 的 {symbol} RefSeq mRNA…", flush=True)
            accession, title, sequence, record_metadata = choose_reference_transcript(symbol, organism)
            metadata[key] = record_metadata
            print(f"{organism['name']} | {accession} | {title} | {len(sequence)} nt", flush=True)
        print("正在检索人源 transcript variant 1…", flush=True)
        accession, title, sequence, record_metadata = choose_transcript_variant(
            GENE_SYMBOL, SPECIES["human"], 1
        )
        metadata["human_variant1"] = record_metadata
        print(f"Homo sapiens | {accession} | {title} | {len(sequence)} nt", flush=True)
        if GENE_SYMBOL == "RRM2" and metadata["human"]["accession"] != "NM_001034.4":
            raise RuntimeError(
                f"Expected the requested RRM2 MANE reference NM_001034.4; NCBI selected "
                f"{metadata['human']['accession']}. Review the accession before analysis."
            )
        if GENE_SYMBOL == "RRM2" and not accession.startswith("NM_001165931"):
            raise RuntimeError(f"Expected RRM2 transcript variant 1 NM_001165931; received {accession}.")
        genbank_path = ROOT / f"{metadata['human']['accession']}.gb"
        genbank_record = fetch_genbank_record(metadata["human"]["accession"], genbank_path)
        cds_start0, cds_end0 = get_cds_coordinates(genbank_record)
        metadata["human_cds"] = {
            "accession": metadata["human"]["accession"],
            "genbank_file": genbank_path.name,
            "start_1based": cds_start0 + 1,
            "end_1based": cds_end0,
            "coordinate_convention": "1-based inclusive",
        }
    else:
        saved_metadata_path = ROOT / "sequence_metadata.json"
        if not saved_metadata_path.exists():
            raise RuntimeError("离线模式需要先联网运行一次，以保存 variant 1 FASTA 和 GenBank 注释。")
        metadata = json.loads(saved_metadata_path.read_text(encoding="utf-8"))
        for key in ("human", "mouse", "human_variant1", "human_cds"):
            if key not in metadata:
                raise RuntimeError("离线注释不完整；请先联网运行主流程以下载 variant 1 和 CDS 注释。")
        genbank_path = ROOT / metadata["human_cds"]["genbank_file"]
        if not genbank_path.exists():
            raise RuntimeError(f"离线模式缺少 GenBank 文件：{genbank_path.name}")
        genbank_record = SeqIO.read(str(genbank_path), "genbank")
        cds_start0, cds_end0 = get_cds_coordinates(genbank_record)
        for key in ("human", "mouse", "human_variant1"):
            sequence, description = read_fasta(ROOT / metadata[key]["fasta_file"])
            print(
                f"{metadata[key]['organism']} | {metadata[key]['accession']} | "
                f"{metadata[key]['transcript_title']} | {len(sequence)} nt",
                flush=True,
            )

    (ROOT / "sequence_metadata.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    write_sequence_report(metadata, ROOT / "sequence_summary.txt")

    human_dna, human_description = read_fasta(ROOT / SPECIES["human"]["fasta"])
    mouse_dna, _ = read_fasta(ROOT / SPECIES["mouse"]["fasta"])
    human_variant1_dna, _ = read_fasta(ROOT / metadata["human_variant1"]["fasta_file"])
    candidates, funnel = build_candidates(human_dna, mouse_dna)
    candidates = annotate_candidate_context(candidates, cds_start0, cds_end0, human_variant1_dna)
    candidates.insert(0, "target_gene", GENE_SYMBOL)
    candidates.insert(1, "human_refseq_accession", metadata["human"]["accession"])
    candidates.insert(2, "mouse_refseq_accession", metadata["mouse"]["accession"])
    candidates.insert(3, "human_variant1_accession", metadata["human_variant1"]["accession"])
    candidates.to_csv(ROOT / "all_candidates.csv", index=False, encoding="utf-8-sig")

    eligible = candidates[candidates["primary_filters_pass"]].copy()
    if len(eligible) >= 20:
        ranked = ranked_candidates(eligible)
    else:
        ranked = candidates.sort_values(
            ["primary_filters_pass", "overall_score", "start_position_1based"],
            ascending=[False, False, True],
        )
    top20 = ranked.head(20).copy().reset_index(drop=True)
    top20.insert(0, "rank", range(1, len(top20) + 1))
    top20.to_csv(ROOT / "top20_sirna.csv", index=False, encoding="utf-8-sig")

    top10_human, top10_conserved, shortlist_counts = build_cds_shortlists(candidates)
    top10_human.to_csv(ROOT / "top10_cds_human.csv", index=False, encoding="utf-8-sig")
    top10_conserved.to_csv(ROOT / "top10_cds_conserved.csv", index=False, encoding="utf-8-sig")

    save_funnel(funnel, ROOT / "filtering_funnel.png")
    save_score_plot(candidates, top10_conserved.head(5), ROOT / "score_distribution.png")
    summary = {
        "gene_symbol": GENE_SYMBOL,
        "human_transcript": metadata["human"],
        "human_variant1_transcript": metadata["human_variant1"],
        "human_cds": metadata["human_cds"],
        "mouse_transcript": metadata["mouse"],
        "human_fasta_header": human_description,
        "candidate_window_length_nt": WINDOW_LENGTH,
        "candidate_step_nt": 1,
        "minimum_spacing_between_shortlist_starts_nt": MIN_START_DISTANCE_NT,
        "candidate_count": len(candidates),
        "passing_primary_filters": int(candidates["primary_filters_pass"].sum()),
        "human_mouse_exactly_conserved_count": int(candidates["mouse_exactly_conserved"].sum()),
        "covers_both_isoforms_count": int(candidates["covers_both_isoforms"].sum()),
        "cds_shortlist_counts": shortlist_counts,
        "top10_cds_human_count": len(top10_human),
        "top10_cds_conserved_count": len(top10_conserved),
        "top20_count": len(top20),
        "top20_includes_candidates_failing_primary_filters": bool(
            len(eligible) < 20 and len(top20) > len(eligible)
        ),
        "hard_filters": [
            "canonical A/C/G/T bases",
            "GC content 30%-52% inclusive",
            "no run of four or more identical bases",
            "no UGUGU or GUCCUUCAA motif on either strand",
        ],
        "scoring_note": (
            "Transparent heuristic weighted GC 30%, guide-end AU asymmetry 25%, "
            "Reynolds rule count 20%, Ui-Tei Class Ia rule count 15%, and simple hairpin score 10%; "
            "sequence red flags receive extra penalties. This is not a validated efficacy predictor."
        ),
        "created_utc": datetime.now(timezone.utc).isoformat(),
    }
    (ROOT / "pipeline_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    print("\n筛选统计：", flush=True)
    for label, count in funnel:
        print(f"  {label}: {count}", flush=True)
    print(f"\n输出目录：{ROOT}", flush=True)
    print(
        f"CDS双亚型合格候选：{shortlist_counts['eligible_cds_dual_isoform']}；"
        f"CDS且人鼠完全保守：{shortlist_counts['eligible_exact_mouse_cds_dual_isoform']}；"
        f"最终CDS保守榜：{len(top10_conserved)}（错配补位 {shortlist_counts['conserved_fallback_added']} 条）。",
        flush=True,
    )
    print(
        "已生成 all_candidates.csv、top20_sirna.csv、top10_cds_human.csv、"
        "top10_cds_conserved.csv、filtering_funnel.png、score_distribution.png。",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"运行失败：{exc}", file=sys.stderr, flush=True)
        raise SystemExit(1)
