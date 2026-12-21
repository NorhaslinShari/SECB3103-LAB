import urllib.error
import urllib.parse
import urllib.request
import streamlit as st

SAMPLES = {
    "Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
    "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1",
}


@st.cache_data(show_spinner=False)
def fetch_genome(accession: str) -> tuple[str, str]:
    acc = accession.strip()
    if not acc:
        raise ValueError("Please enter an NCBI accession.")

    params = urllib.parse.urlencode(
        {
            "db": "nuccore",
            "id": acc,
            "rettype": "fasta",
            "retmode": "text",
        }
    )
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{params}"

    try:
        with urllib.request.urlopen(url, timeout=20) as resp:
            raw = resp.read().decode("utf-8", errors="replace").strip()
    except urllib.error.URLError as exc:
        raise RuntimeError(f"Network error contacting NCBI: {exc.reason}") from exc

    if not raw or raw.startswith("Error") or not raw.startswith(">"):
        raise ValueError(f"Accession '{acc}' was not found or did not return FASTA data.")

    lines = [line.strip() for line in raw.splitlines() if line.strip()]
    description = lines[0][1:].strip()
    sequence = "".join(lines[1:]).upper()

    if not sequence:
        raise ValueError(f"No sequence bases returned for '{acc}'.")

    return description, sequence


def gc_content_pct(seq: str) -> float:
    valid = [b for b in seq if b in ("A", "C", "G", "T")]
    if not valid:
        return 0.0
    gc = sum(1 for b in valid if b in ("G", "C"))
    return (gc / len(valid)) * 100.0


def render_genome_tab() -> None:
    st.subheader("Genome")

    preset_label = st.selectbox("Sample genome", list(SAMPLES.keys()))
    custom_acc = st.text_input(
        "Or type any NCBI accession",
        value=SAMPLES[preset_label],
    )

    if st.button("Fetch Genome", type="primary"):
        try:
            desc, seq = fetch_genome(custom_acc)
            st.session_state["genome"] = {
                "accession": custom_acc.strip(),
                "description": desc,
                "sequence": seq,
                "length": len(seq),
                "gc_content": gc_content_pct(seq),
            }
        except Exception as exc:
            st.error(str(exc))

    genome = st.session_state.get("genome")
    if genome:
        st.write("**Description:**", genome["description"])
        col1, col2, col3 = st.columns(3)
        col1.metric("Accession", genome["accession"])
        col2.metric("Length (bp)", f"{genome['length']:,}")
        col3.metric("GC Content (%)", f"{genome['gc_content']:.2f}%")