import streamlit as st
import pandas as pd

st.set_page_config(page_title="DNA Sequence Analyzer", page_icon="🧬", layout="wide", initial_sidebar_state="expanded")

# ---------- Codon table ----------
# Letters are listed in T, C, A, G order. Each letter in AMINO is one codon.
BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = {}
i = 0
for a in BASES:
    for b in BASES:
        for c in BASES:
            CODONS[a + b + c] = AMINO[i]
            i = i + 1


# ---------- Helper functions ----------
def translate(dna):
    """Turn DNA into protein, 3 letters at a time."""
    protein = ""
    for i in range(0, len(dna) - 2, 3):
        protein = protein + CODONS[dna[i:i + 3]]
    return protein


def find_orfs(dna, strand):
    """Find pieces that start with ATG and end at a stop codon."""
    orfs = []
    for start in range(len(dna) - 2):
        if dna[start:start + 3] != "ATG":
            continue
        protein = translate(dna[start:])
        if "*" not in protein:
            continue
        protein = protein[:protein.index("*") + 1]
        length = len(protein) * 3
        orfs.append({
            "Strand": strand,
            "Frame": strand + str(start % 3 + 1),
            "Start": start + 1,
            "End": start + length,
            "Length (bp)": length,
            "DNA": dna[start:start + length],
            "Protein": protein,
        })
    return orfs


# ---------- Header and sidebar ----------
st.markdown("""
<style>
.block-container {padding-top: 2rem; padding-bottom: 3rem;}
.hero {padding: 1.35rem 1.5rem; border-radius: 16px; margin-bottom: 1rem;
       background: linear-gradient(120deg, rgba(35,120,110,.16), rgba(70,110,180,.12));
       border: 1px solid rgba(120,140,150,.25);}
.hero h1 {margin: 0 0 .25rem 0;}
</style>
<div class="hero">
<h1>🧬 DNA Sequence Analyzer</h1>
<div>A student-built bioinformatics toolkit for sequence composition,
transcription, translation, reading frames and ORF exploration.</div>
</div>
""", unsafe_allow_html=True)

with st.sidebar:
    st.header("About this project")
    st.write("Enter a DNA sequence or upload a FASTA/text file.")
    st.caption("Accepted letters: A, T, G and C. Lines beginning with > are ignored.")
    st.divider()
    st.caption("Educational tool. ORF positions start at 1 and include the end letter.")

input_tab, about_tab = st.tabs(["🔬 Analyze sequence", "ℹ️ How to use"])

# Filled first, so it still shows if the input has an error
with about_tab:
    st.subheader("How to use the analyzer")
    st.write("1. Paste DNA or upload a FASTA/text file.")
    st.write("2. Click Analyze DNA sequence.")
    st.write("3. Explore the result tabs.")
    st.write("4. Download your report or ORF table.")
    st.info("This is a learning tool. It does not predict what a gene does. "
            "Analyze one FASTA record at a time, because multiple records get joined.")

# Everything below goes inside the first tab
with input_tab:

    # ---------- Input ----------
    left, right = st.columns([1.25, 1])
    with left:
        file = st.file_uploader("Upload a FASTA or text file", type=["fasta", "fa", "fna", "txt"])
        default = "ATGGCTTTTGGTTAATAG"
        if file:
            default = file.getvalue().decode("utf-8", errors="replace") or default
        text = st.text_area("Or paste your DNA sequence", default, height=150)
        clicked = st.button("Analyze DNA sequence", type="primary")
    with right:
        st.markdown("""#### What this tool calculates
    - Sequence validation and length
    - A, T, G and C counts
    - GC%, AT%, GC/AT ratio and frequencies
    - Complement, reverse complement and RNA
    - Translation in all six reading frames
    - Complete ATG-to-stop ORFs""")

    # Remember the text from the last button click
    if clicked or "saved" not in st.session_state:
        st.session_state["saved"] = text

    # Skip FASTA header lines, remove spaces, make capital
    lines = [line.strip() for line in st.session_state["saved"].splitlines()
             if not line.strip().startswith(">")]
    dna = "".join("".join(lines).split()).upper()

    if dna == "":
        st.error("Please enter a DNA sequence.")
        st.stop()
    wrong = set(dna) - set("ATGC")
    if wrong:
        st.error("Invalid characters: " + ", ".join(sorted(wrong)))
        st.stop()

    # ---------- Calculations ----------
    length = len(dna)
    gc = dna.count("G") + dna.count("C")
    at = length - gc
    gc_percent = gc / length * 100
    ratio = round(gc / at, 3) if at > 0 else "Undefined"

    complement = dna.translate(str.maketrans("ATGC", "TACG"))
    reverse_complement = complement[::-1]
    rna = dna.replace("T", "U")

    frames = {}
    for n in range(3):
        frames["+" + str(n + 1)] = translate(dna[n:])
    for n in range(3):
        frames["-" + str(n + 1)] = translate(reverse_complement[n:])

    orfs = find_orfs(dna, "+") + find_orfs(reverse_complement, "-")

    # ---------- Results ----------
    st.success("Valid DNA sequence")
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Length", str(length) + " bp")
    c2.metric("GC content", str(round(gc_percent, 2)) + "%")
    c3.metric("AT content", str(round(100 - gc_percent, 2)) + "%")
    c4.metric("GC/AT ratio", ratio)

    tab1, tab2, tab3, tab4, tab5 = st.tabs(
        ["Counts", "Transforms", "Translation", "ORFs", "Download"]
    )

    with tab1:
        table = pd.DataFrame({
            "Letter": list("ATGC"),
            "Name": ["Adenine", "Thymine", "Guanine", "Cytosine"],
            "Count": [dna.count(x) for x in "ATGC"],
            "Frequency": [dna.count(x) / length for x in "ATGC"],
            "Percentage": [dna.count(x) / length * 100 for x in "ATGC"],
        })
        st.dataframe(table, hide_index=True)
        st.bar_chart(table.set_index("Letter")["Count"])

    with tab2:
        st.write("DNA complement")
        st.code(complement, language=None)
        st.write("Reverse complement")
        st.code(reverse_complement, language=None)
        st.write("RNA transcript")
        st.code(rna, language=None)

    with tab3:
        st.caption("* means stop")
        for name, protein in frames.items():
            st.write("Reading frame " + name)
            st.code(protein or "(No complete codons)", language=None)

    with tab4:
        st.caption("Positions on the - strand are counted on the reverse complement.")
        if orfs:
            st.dataframe(pd.DataFrame(orfs), hide_index=True)
        else:
            st.info("No complete ORFs found.")

    with tab5:
        report = f"""DNA SEQUENCE ANALYSIS REPORT
Length: {length} bp
DNA: {dna}
GC content: {gc_percent:.2f}%
AT content: {100 - gc_percent:.2f}%
GC/AT ratio: {ratio}
Counts: A={dna.count("A")} T={dna.count("T")} G={dna.count("G")} C={dna.count("C")}
RNA: {rna}
Complement: {complement}
Reverse complement: {reverse_complement}
ORFs found: {len(orfs)}
"""
        for name, protein in frames.items():
            report += f"Frame {name}: {protein}\n"
        st.download_button("Download report", report, "dna_report.txt")
        if orfs:
            csv = pd.DataFrame(orfs).to_csv(index=False)
            st.download_button("Download ORF table", csv, "dna_orfs.csv")