# DNA & Protein Sequence Analyzer

A Python CLI tool built with **Biopython** and **Matplotlib** that parses FASTA files (or pasted DNA/RNA sequences) to compute core molecular biology metrics, export a CSV summary, and generate comparison charts.

## Features
- Parses single or multi-record `.fasta` files using `Bio.SeqIO` (plus direct terminal input)
- Normalizes whitespace/casing, converts RNA (`U -> T`), and validates nucleotides
- Computes base counts (`A/T/G/C`), **GC% / AT%**, and **duplex hydrogen bond count**
- Outputs complement, reverse complement, mRNA transcript, and translated amino-acid sequence (both full reading frame and up to the first stop codon) with amino-acid composition percentages
- Exports `results_summary.csv` and `output_analysis.png`

## How to Run
```bash
pip install -r requirements.txt
python analyzer.py
```
Press `1` and hit **Enter** to run on the bundled `sample_sequences.fasta`, or choose `2` to paste your own DNA/RNA sequence.

## Sample Chart
![Sequence Analysis Chart](output_analysis.png)
