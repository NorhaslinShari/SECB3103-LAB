from typing import Dict, List, Tuple

import pandas as pd
import streamlit as st


def _build_report_rows(rows: List[dict]) -> List[dict]:
    report_rows: List[dict] = []
    for i, r in enumerate(rows, start=1):
        fwd = r.get("fwd_offsets") or []
        rev = r.get("rev_offsets") or []

        if fwd and rev:
            strand_label = "both"
            offsets_str = f"fwd: {','.join(map(str, fwd))} | rev: {','.join(map(str, rev))}"
        elif fwd:
            strand_label = "forward"
            offsets_str = ",".join(map(str, fwd))
        elif rev:
            strand_label = "reverse complement"
            offsets_str = ",".join(map(str, rev))
        else:
            strand_label = "no match"
            offsets_str = ""

        report_rows.append(
            {
                "name": r.get("read_id") or f"read_{r.get('index', i)}",
                "strand": strand_label,
                "offsets": offsets_str,
            }
        )
    return report_rows


def _summarize_counts(rows: List[dict]) -> Dict[str, float]:
    total = len(rows)
    forward = sum(1 for r in rows if r.get("fwd_offsets"))
    reverse_only = sum(
        1 for r in rows if r.get("rev_offsets") and not r.get("fwd_offsets")
    )
    # Counted from the offsets, so forward + reverse only + unmatched = total
    matched = forward + reverse_only
    unmatched = total - matched

    return {
        "total": total,
        "matched": matched,
        "unmatched": unmatched,
        "matched_pct": (matched / total * 100.0) if total else 0.0,
        "unmatched_pct": (unmatched / total * 100.0) if total else 0.0,
        "forward": forward,
        "reverse_only": reverse_only,
    }


def render_report_tab() -> None:
    st.subheader("Report")

    payload = st.session_state.get("tab2_results")
    if not payload:
        st.info("Run matching in Tab 2 first to generate the report.")
        return

    session_genome = st.session_state.get("genome") or {}
    accession = payload.get("accession") or session_genome.get("accession") or "Unknown"
    description = session_genome.get("description", "")
    reads_filename = payload.get("reads_filename", "uploaded_reads.fastq")
    res_map: Dict[str, Tuple[List[dict], float]] = payload.get("results_by_algo") or {}

    if not res_map:
        st.warning("No algorithm results found. Run matching in Tab 2 again.")
        return

    if len(res_map) > 1:
        selected_alg = st.radio(
            "Show results from",
            options=list(res_map.keys()),
            horizontal=True,
            key="tab3_source_alg",
        )
    else:
        selected_alg = next(iter(res_map))

    rows, _ = res_map[selected_alg]
    stats = _summarize_counts(rows)

    # 1. Genome, number of reads, algorithm used
    st.markdown(f"**Genome:** `{accession}` | **Reads file:** {reads_filename}")
    if description:
        st.caption(description)

    m1, m2, m3 = st.columns(3)
    m1.metric("Number of Reads", f"{stats['total']:,}")
    m2.metric("Algorithm Used", ", ".join(res_map.keys()))
    m3.metric("Genome Length (bp)", f"{len(payload.get('genome', '')):,}")

    # 2. Match / no match, as numbers and percentages
    st.markdown("#### Match Summary")
    s1, s2 = st.columns(2)
    s1.metric("Matched", f"{stats['matched']} ({stats['matched_pct']:.1f}%)")
    s2.metric("Did Not Match", f"{stats['unmatched']} ({stats['unmatched_pct']:.1f}%)")

    # 3. Strand counts
    st.markdown("#### Strand Summary")
    s3, s4 = st.columns(2)
    s3.metric("Forward Strand", stats["forward"])
    s4.metric("Reverse Complement Only", stats["reverse_only"])

    # 4. Execution time of each algorithm
    st.markdown("#### Execution Time")
    time_cols = st.columns(len(res_map))
    for col, (alg_name, (_, elapsed)) in zip(time_cols, res_map.items()):
        col.metric(f"{alg_name} (s)", f"{elapsed:.6f}")

    # 5. One row per read, downloadable as CSV
    st.markdown("#### Per-Read Results")
    report_df = pd.DataFrame(_build_report_rows(rows), columns=["name", "strand", "offsets"])
    st.dataframe(report_df, use_container_width=True, hide_index=True)

    safe_alg = selected_alg.lower().replace(" ", "_")
    st.download_button(
        label="Download CSV",
        data=report_df.to_csv(index=False).encode("utf-8"),
        file_name=f"sequence_matching_report_{accession}_{safe_alg}.csv",
        mime="text/csv",
        key="tab3_download_csv",
    )


if __name__ == "__main__":
    st.set_page_config(page_title="Tab 3 · Report", layout="wide")
    render_report_tab()