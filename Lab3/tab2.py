import time
from typing import Dict, List, Tuple

import pandas as pd
import streamlit as st

# ---------------------------------------------------------------------------
# 1. Core Bioinformatics & Matching Functions
# ---------------------------------------------------------------------------
COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(seq: str) -> str:
    """Reverse complement of a DNA sequence (A<->T, C<->G)."""
    return seq.translate(COMPLEMENT)[::-1]


def naive(p: str, t: str) -> List[int]:
    """Return all 0-based start offsets where pattern p occurs in text t."""
    m, n = len(p), len(t)
    if m == 0 or m > n:
        return []
    return [i for i in range(n - m + 1) if t[i : i + m] == p]


def _bad_char_table(p: str) -> Dict[str, int]:
    """Last occurrence index of each character in pattern p."""
    return {ch: idx for idx, ch in enumerate(p)}


def _good_suffix_table(p: str) -> List[int]:
    """Compute shift distances using the strong good-suffix rule."""
    m = len(p)
    suffix = [0] * m
    suffix[m - 1] = m

    g = m - 1
    f = 0
    for i in range(m - 2, -1, -1):
        if i > g and suffix[i + m - 1 - f] < i - g:
            suffix[i] = suffix[i + m - 1 - f]
        else:
            if i < g:
                g = i
            f = i
            while g >= 0 and p[g] == p[g + m - 1 - f]:
                g -= 1
            suffix[i] = f - g

    shifts = [m] * m
    j = 0
    for i in range(m - 1, -1, -1):
        if suffix[i] == i + 1:
            while j < m - 1 - i:
                if shifts[j] == m:
                    shifts[j] = m - 1 - i
                j += 1
    for i in range(m - 1):
        shifts[m - 1 - suffix[i]] = m - 1 - i
    return shifts


def boyer_moore(p: str, t: str) -> List[int]:
    """Return all 0-based start offsets where p occurs in t."""
    m, n = len(p), len(t)
    if m == 0 or m > n:
        return []

    bad_char = _bad_char_table(p)
    good_suffix = _good_suffix_table(p)
    offsets: List[int] = []

    s = 0
    while s <= n - m:
        j = m - 1
        while j >= 0 and p[j] == t[s + j]:
            j -= 1
        if j < 0:
            offsets.append(s)
            s += good_suffix[0]
        else:
            s += max(1, j - bad_char.get(t[s + j], -1), good_suffix[j])
    return offsets


assert revcomp("CTGTCGA") == "TCGACAG"
assert naive("GCGTA", "GTCTAAGCTAGGCGTA") == [11]
assert boyer_moore("GCGTA", "GTCTAAGCTAGGCGTA") == [11]


# ---------------------------------------------------------------------------
# 2. Parser & Strand-Aware Runner
# ---------------------------------------------------------------------------
def parse_fastq_reads(raw_text: str, max_reads: int | None = None) -> List[Tuple[str, str]]:
    """Parse FASTQ text into (header, seq) tuples, skipping truncated tails."""
    lines = [line.rstrip("\r\n") for line in raw_text.splitlines()]
    reads: List[Tuple[str, str]] = []
    i = 0
    while i + 3 < len(lines):
        header = lines[i].strip()
        seq = lines[i + 1].strip().upper()
        plus = lines[i + 2].strip()
        qual = lines[i + 3].strip()
        if header.startswith("@") and plus.startswith("+") and len(qual) == len(seq):
            reads.append((header, seq))
            if max_reads is not None and len(reads) >= max_reads:
                break
        i += 4
    return reads


def run_matcher(
    reads: List[Tuple[str, str]],
    genome: str,
    algorithm: str,
) -> Tuple[List[dict], float]:
    matcher = naive if algorithm == "Naive" else boyer_moore
    rows: List[dict] = []

    t0 = time.perf_counter()
    for idx, (header, seq) in enumerate(reads):
        rc_seq = revcomp(seq)
        fwd_offsets = matcher(seq, genome)
        rev_offsets = matcher(rc_seq, genome)

        strands = []
        if fwd_offsets:
            strands.append("forward")
        if rev_offsets:
            strands.append("reverse")

        all_offsets = sorted(set(fwd_offsets + rev_offsets))
        rows.append(
            {
                "index": idx,
                "read_id": header.split()[0],
                "matched": bool(fwd_offsets or rev_offsets),
                "total_matches": len(fwd_offsets) + len(rev_offsets),
                "strand": ", ".join(strands) if strands else "none",
                "fwd_offsets": fwd_offsets,
                "rev_offsets": rev_offsets,
                "offsets_str": ", ".join(str(x) for x in all_offsets),
                "seq": seq,
                "rc_seq": rc_seq,
            }
        )
    return rows, time.perf_counter() - t0


def build_alignment_preview(
    genome: str,
    query_seq: str,
    offset: int,
    read_label: str = "READ",
    flank: int = 15,
) -> str:
    start = max(0, offset - flank)
    end = min(len(genome), offset + len(query_seq) + flank)
    ref_slice = genome[start:end]

    pad = offset - start
    query_line = (" " * pad) + query_seq
    match_line = (" " * pad) + "".join(
        "|" if offset + i < len(genome) and genome[offset + i] == ch else "."
        for i, ch in enumerate(query_seq)
    )
    return (
        f"Genome [{start}:{end}]  (match offset={offset})\n"
        f"REF:        {ref_slice}\n"
        f"MATCH:      {match_line}\n"
        f"{read_label}: {query_line}"
    )


# ---------------------------------------------------------------------------
# 3. Tab 2 UI
# ---------------------------------------------------------------------------
def render_matching_tab() -> None:
    st.subheader("Matching")

    session_genome = st.session_state.get("genome") or {}
    genome = session_genome.get("sequence", "")

    if genome:
        st.caption(
            f"Using genome from Tab 1: **{session_genome.get('accession', 'loaded')}** "
            f"({session_genome.get('length', len(genome)):,} bp)"
        )
    else:
        st.warning("No genome loaded yet. Fetch one in Tab 1 first.")

    reads_file = st.file_uploader(
        "Reads file (FASTQ)",
        type=["fastq", "fq", "txt"],
        key="tab2_reads_file",
    )

    col_a, col_b = st.columns(2)
    with col_a:
        num_reads = st.number_input(
            "How many reads to match",
            min_value=1,
            max_value=50000,
            value=100,
            step=10,
            key="tab2_num_reads",
        )
    with col_b:
        algo_choice = st.selectbox(
            "Algorithm",
            options=["Naive", "Boyer-Moore", "both"],
            key="tab2_algo",
        )

    with st.expander("Quick lambda check (EcoRI GAATTC)"):
        if st.button("Check GAATTC in genome", key="tab2_ecori_btn"):
            if not genome:
                st.warning("Fetch a genome in Tab 1 first.")
            else:
                expected = [21225, 26103, 31746, 39167, 44971]
                nv_hits = naive("GAATTC", genome)
                bm_hits = boyer_moore("GAATTC", genome)
                st.write(f"Naive: {nv_hits}")
                st.write(f"Boyer-Moore: {bm_hits}")
                st.write(f"Matches expected lambda offsets: {bm_hits == expected}")

    mismatch_warning = False
    if st.button("Run Matching", type="primary", key="tab2_run_btn"):
        if reads_file is None:
            st.error("Please upload a FASTQ reads file.")
            return
        if not genome:
            st.error("No reference genome in session state. Fetch one in Tab 1 first.")
            return

        raw_fastq = reads_file.getvalue().decode("utf-8", errors="ignore")
        reads = parse_fastq_reads(raw_fastq, max_reads=int(num_reads))
        if not reads:
            st.error("No complete FASTQ records could be parsed.")
            return

        algos_to_run = ["Naive", "Boyer-Moore"] if algo_choice == "both" else [algo_choice]
        results_by_algo = {alg: run_matcher(reads, genome, alg) for alg in algos_to_run}

        if len(algos_to_run) == 2:
            nv_sigs = [(r["fwd_offsets"], r["rev_offsets"]) for r in results_by_algo["Naive"][0]]
            bm_sigs = [(r["fwd_offsets"], r["rev_offsets"]) for r in results_by_algo["Boyer-Moore"][0]]
            mismatch_warning = nv_sigs != bm_sigs

        st.session_state["tab2_results"] = {
            "accession": session_genome.get("accession", "session"),
            "reads_filename": reads_file.name,
            "num_reads_requested": int(num_reads),
            "num_reads_parsed": len(reads),
            "algorithm": algo_choice,
            "results_by_algo": results_by_algo,
            "genome": genome,
            "mismatch_warning": mismatch_warning,
        }

    payload = st.session_state.get("tab2_results")
    if not payload:
        return

    if payload.get("mismatch_warning"):
        st.warning(
            "Mismatch detected between Naive and Boyer-Moore offsets—check boyer_moore() implementation."
        )

    res_map = payload["results_by_algo"]
    genome = payload["genome"]
    table_cols = ["read_id", "matched", "total_matches", "strand", "fwd_offsets", "rev_offsets"]

    if len(res_map) == 2:
        c1, c2 = st.columns(2)
        for col, alg in zip([c1, c2], ["Naive", "Boyer-Moore"]):
            rows, elapsed = res_map[alg]
            with col:
                st.subheader(alg)
                st.metric("Execution time (s)", f"{elapsed:.6f}")
                st.dataframe(
                    pd.DataFrame(rows)[table_cols],
                    use_container_width=True,
                )
        preview_algo = st.radio(
            "Results source for preview",
            ["Naive", "Boyer-Moore"],
            horizontal=True,
            key="tab2_preview_algo",
        )
        active_rows, _ = res_map[preview_algo]
    else:
        alg = next(iter(res_map))
        active_rows, elapsed = res_map[alg]
        st.metric(f"{alg} execution time (s)", f"{elapsed:.6f}")
        st.dataframe(
            pd.DataFrame(active_rows)[table_cols],
            use_container_width=True,
        )

    st.subheader("Alignment Preview")
    matched_rows = [r for r in active_rows if r["matched"]]
    if not matched_rows:
        st.info("No matched reads in the selected subset to preview.")
        return

    options = {f"{r['index']}: {r['read_id']} ({r['strand']})": r for r in matched_rows}
    chosen = options[
        st.selectbox("Select a matched read", list(options.keys()), key="tab2_preview_read")
    ]

    strand_choices = []
    if chosen["fwd_offsets"]:
        strand_choices.append("forward")
    if chosen["rev_offsets"]:
        strand_choices.append("reverse")

    preview_strand = st.radio(
        "Strand to draw",
        strand_choices,
        horizontal=True,
        key="tab2_preview_strand",
    )
    offsets = chosen["fwd_offsets"] if preview_strand == "forward" else chosen["rev_offsets"]
    query_seq = chosen["seq"] if preview_strand == "forward" else chosen["rc_seq"]
    read_label = "READ(fwd)" if preview_strand == "forward" else "READ(rc)"
    chosen_offset = st.selectbox("Offset", offsets, key="tab2_preview_offset")

    st.code(
        build_alignment_preview(genome, query_seq, chosen_offset, read_label=read_label),
        language="text",
    )


if __name__ == "__main__":
    st.set_page_config(page_title="Tab 2 · Matching", layout="wide")
    render_matching_tab()