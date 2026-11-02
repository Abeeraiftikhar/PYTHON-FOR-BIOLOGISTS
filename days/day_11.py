

# ==============================================================================
# Day 11: FASTA Sequence Metrics & Threshold Filtering
# ==============================================================================

import os
from pathlib import Path

def calculate_metrics(sequence: str) -> tuple[float, float]:
    """Calculates GC percentage and AT/GC ratio for a given sequence."""
    if not sequence:
        return 0.0, 0.0
    seq = sequence.upper()
    g = seq.count('G')
    c = seq.count('C')
    a = seq.count('A')
    t = seq.count('T')
    
    gc_count = g + c
    at_count = a + t
    
    gc_content = (gc_count / len(seq)) * 100
    at_gc_ratio = (at_count / gc_count) if gc_count > 0 else 0.0
    
    return gc_content, at_gc_ratio


def process_tp53_dataset(min_gc_threshold: float = 55.0):
    filename = "TP53_Multifasta.fasta"
    
    # Path Fallback: Check Downloads, then current script directory
    fasta_path = Path.home() / "Downloads" / filename
    if not fasta_path.exists():
        fasta_path = Path(__file__).parent / filename

    if not fasta_path.exists():
        raise FileNotFoundError(f"Could not locate '{filename}' in Downloads or script directory.")
    

# Parse Multi-FASTA file
    records = []
    current_header = ""
    current_seq = []

    with open(fasta_path, "r") as file:
        for line in file:
            line = line.strip()
            if line.startswith(">"):
                if current_header:
                    records.append((current_header, "".join(current_seq)))
                    current_seq = []
                current_header = line[1:]
            else:
                current_seq.append(line)
        if current_header:
            records.append((current_header, "".join(current_seq)))



    # Generate Analysis Report
    output_path = fasta_path.parent / "TP53_Day11_Metrics_Report.txt"
    
    with open(output_path, "w") as out:
        out.write(f"DAY 11: TP53 SEQUENCE METRICS & FILTERING REPORT | Total Input: {len(records)}\n")
        out.write("=" * 75 + "\n\n")

        filtered_count = 0
        for idx, (header, seq) in enumerate(records, 1):
            gc_pct, ratio = calculate_metrics(seq)
            is_high_gc = gc_pct >= min_gc_threshold
            
            if is_high_gc:
                filtered_count += 1

            out.write(f"Record [{idx}/{len(records)}]\n")
            out.write(f"Header    : {header}\n")
            out.write(f"Length    : {len(seq)} bp\n")
            out.write(f"GC Content: {gc_pct:.2f}%\n")
            out.write(f"AT/GC     : {ratio:.2f}\n")
            out.write(f"Filter    : {'PASSED (High GC)' if is_high_gc else 'SKIPPED'}\n")
            out.write(f"Sequence  : {seq[:60]}...\n" if len(seq) > 60 else f"Sequence  : {seq}\n")
            out.write("-" * 75 + "\n")

        out.write(f"\nSUMMARY: {filtered_count}/{len(records)} records passed the >={min_gc_threshold}% GC threshold.\n")

    # Automatically launch report in VS Code
    os.system(f'code "{output_path}"')

if __name__ == "__main__":
    process_tp53_dataset(min_gc_threshold=55.0)