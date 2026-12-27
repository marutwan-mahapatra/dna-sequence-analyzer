import csv
import os
from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq

VALID_DNA_BASES = {"A", "T", "G", "C"}


def clean_dna_sequence(raw_seq: str) -> tuple[str, bool]:
    """Normalize input, optionally convert RNA (U -> T), and validate bases."""
    seq_str = "".join(raw_seq.split()).upper()
    if not seq_str:
        raise ValueError("Sequence is empty.")

    converted_rna = False
    if "U" in seq_str and "T" not in seq_str:
        seq_str = seq_str.replace("U", "T")
        converted_rna = True

    invalid = sorted(set(seq_str) - VALID_DNA_BASES)
    if invalid:
        raise ValueError(f"Invalid nucleotide(s) found: {', '.join(invalid)}")

    return seq_str, converted_rna


def analyze_sequence(seq_id: str, raw_seq: str) -> dict:
    """Compute DNA metrics, RNA transcript, protein translation, and AA breakdown."""
    seq_str, converted_rna = clean_dna_sequence(raw_seq)
    dna_seq = Seq(seq_str)
    length = len(seq_str)

    counts = {base: seq_str.count(base) for base in ("A", "T", "G", "C")}
    gc_percent = ((counts["G"] + counts["C"]) / length) * 100
    at_percent = ((counts["A"] + counts["T"]) / length) * 100
    duplex_h_bonds = 2 * (counts["A"] + counts["T"]) + 3 * (counts["G"] + counts["C"])

    remainder = length % 3
    coding_dna = dna_seq[: length - remainder] if remainder else dna_seq

    if len(coding_dna) > 0:
        protein_full = str(coding_dna.translate(to_stop=False))
        protein_before_stop = str(coding_dna.translate(to_stop=True))
    else:
        protein_full = ""
        protein_before_stop = ""

    stop_codons = protein_full.count("*")
    if protein_before_stop:
        aa_counts = Counter(protein_before_stop)
        aa_percent = {
            aa: round((count / len(protein_before_stop)) * 100, 1)
            for aa, count in aa_counts.most_common()
        }
    else:
        aa_percent = {}

    return {
        "id": seq_id,
        "length_bp": length,
        "A": counts["A"],
        "T": counts["T"],
        "G": counts["G"],
        "C": counts["C"],
        "gc_percent": round(gc_percent, 2),
        "at_percent": round(at_percent, 2),
        "duplex_h_bonds": duplex_h_bonds,
        "converted_rna": converted_rna,
        "partial_bases_trimmed": remainder,
        "complement": str(dna_seq.complement()),
        "reverse_complement": str(dna_seq.reverse_complement()),
        "mrna": str(dna_seq.transcribe()),
        "protein_full": protein_full,
        "protein_before_stop": protein_before_stop,
        "stop_codons": stop_codons,
        "aa_percent": aa_percent,
    }


def print_report(result: dict) -> None:
    """Print formatted sequence analysis to the terminal."""
    print("\n" + "=" * 60)
    print(f"Sequence ID          : {result['id']}")
    print(f"Length               : {result['length_bp']} bp")
    if result["converted_rna"]:
        print("Note                 : RNA input detected (U converted to T).")
    if result["partial_bases_trimmed"]:
        print(f"Note                 : Trimmed {result['partial_bases_trimmed']} trailing base(s) for codon translation.")
    print(f"Base Counts          : A={result['A']}, T={result['T']}, G={result['G']}, C={result['C']}")
    print(f"GC% / AT%            : {result['gc_percent']}% / {result['at_percent']}%")
    print(f"Duplex H-Bonds       : {result['duplex_h_bonds']}")
    print(f"Complement           : {result['complement']}")
    print(f"Reverse Complement   : {result['reverse_complement']}")
    print(f"mRNA Transcript      : {result['mrna']}")
    print(f"Protein (Full Frame) : {result['protein_full'] or 'N/A'}  (Stop codons: {result['stop_codons']})")
    print(f"Protein (To 1st Stop): {result['protein_before_stop'] or 'N/A'}")
    if result["aa_percent"]:
        top_aa = ", ".join(f"{aa}: {pct}%" for aa, pct in list(result["aa_percent"].items())[:6])
        print(f"Top Amino Acids      : {top_aa}")


def save_csv(results: list[dict], output_path: str = "results_summary.csv") -> None:
    """Export core metrics to a CSV summary file."""
    fieldnames = [
        "id", "length_bp", "A", "T", "G", "C",
        "gc_percent", "at_percent", "duplex_h_bonds",
        "stop_codons", "protein_before_stop",
    ]
    with open(output_path, "w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()
        for row in results:
            writer.writerow({key: row[key] for key in fieldnames})
    print(f"\nSaved summary table -> {output_path}")


def save_chart(results: list[dict], output_path: str = "output_analysis.png") -> None:
    """Generate side-by-side nucleotide composition and GC%/AT% comparison charts."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("Note: Install matplotlib (`pip install matplotlib`) to generate charts.")
        return

    labels = [r["id"][:18] for r in results]
    x = list(range(len(results)))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

    # Plot 1: Base composition (%)
    width1 = 0.2
    colors = {"A": "#2E86AB", "T": "#F18F01", "G": "#2A9D8F", "C": "#E63946"}
    for i, base in enumerate(("A", "T", "G", "C")):
        pct_vals = [(r[base] / r["length_bp"]) * 100 for r in results]
        positions = [pos + (i - 1.5) * width1 for pos in x]
        ax1.bar(positions, pct_vals, width=width1, label=base, color=colors[base])

    ax1.set_title("Nucleotide Composition (%)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, rotation=12, ha="right")
    ax1.set_ylabel("Percentage (%)")
    ax1.set_ylim(0, 100)
    ax1.legend(ncol=4, loc="upper right", fontsize=8)
    ax1.grid(axis="y", linestyle="--", alpha=0.4)

    # Plot 2: GC% vs AT%
    width2 = 0.35
    gc_vals = [r["gc_percent"] for r in results]
    at_vals = [r["at_percent"] for r in results]
    ax2.bar([p - width2 / 2 for p in x], gc_vals, width=width2, label="GC%", color="#264653")
    ax2.bar([p + width2 / 2 for p in x], at_vals, width=width2, label="AT%", color="#E9C46A")
    ax2.axhline(50, color="gray", linestyle=":", linewidth=1, label="50% Line")

    ax2.set_title("GC% vs AT% Comparison")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=12, ha="right")
    ax2.set_ylabel("Percentage (%)")
    ax2.set_ylim(0, 105)
    ax2.legend(loc="upper right", fontsize=8)
    ax2.grid(axis="y", linestyle="--", alpha=0.4)

    plt.tight_layout()
    plt.savefig(output_path, dpi=150)
    plt.close()
    print(f"Saved comparison chart -> {output_path}")


def load_fasta_records(filepath: str) -> list[dict]:
    """Parse all records from a FASTA file using Biopython SeqIO."""
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"FASTA file not found: {filepath}")

    results = []
    for record in SeqIO.parse(filepath, "fasta"):
        results.append(analyze_sequence(record.id, str(record.seq)))

    if not results:
        raise ValueError("No valid FASTA records found in the file.")
    return results


def main() -> None:
    print("DNA & Protein Sequence Analyzer")
    print("1. Analyze a FASTA file (default: sample_sequences.fasta)")
    print("2. Paste a raw DNA or RNA sequence")
    choice = input("Choose an option (1 or 2): ").strip()

    try:
        if choice == "2":
            seq_id = input("Enter sequence label (default: Custom_Seq): ").strip() or "Custom_Seq"
            raw_seq = input("Paste DNA/RNA sequence: ").strip()
            results = [analyze_sequence(seq_id, raw_seq)]
        else:
            path = input("Enter FASTA path (press Enter for sample_sequences.fasta): ").strip()
            path = path or "sample_sequences.fasta"
            results = load_fasta_records(path)

        for result in results:
            print_report(result)

        save_csv(results)
        save_chart(results)

    except (FileNotFoundError, ValueError) as exc:
        print(f"\nError: {exc}")


if __name__ == "__main__":
    main()
