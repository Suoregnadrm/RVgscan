# RVgscan (Rotavirus gRNA scanner)

A local web tool that scans a set of **aligned** DNA sequences for conserved
CRISPR cut-site motifs, designs a primer pair around each conserved gRNA
candidate with `primer3`, and reports the two DNA fragments a Cas cleavage
at that site would produce.

## Setup

```bash
pip install -r requirements.txt
```

## Run

```bash
streamlit run rvgscan_app.py
```

This opens the app in your browser (usually `http://localhost:8501`).

## Input

Either:
- **Paste sequences** — FASTA text, one sequence per line, or CSV text with
  a `Sequence` column, or
- **Upload CSV** — a `.csv` file with a `Sequence` column.

All sequences must be the **same length** (this pipeline assumes they're
already aligned).


## Output columns

`Sequence_ID, Position of PAM, gRNA_Sequence, gRNA_Position, PAM,
Left_Primer_Sequence, Left_Primer_Position, Left_Primer_%, Left_Primer_Tm, Left_Primer_GC%,
Right_Primer_Sequence, Right_Primer_Position, Right_Primer_%, Right_Primer_Tm, Right_Primer_GC%,
Cleaved_Fragment_1, Cleaved_Fragment_2, Difference_in_Fragment_Lengths, Product_Size`

Results can be downloaded as CSV from the app.
