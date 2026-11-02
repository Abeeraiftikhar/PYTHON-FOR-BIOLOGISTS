

# ==============================================================================
# Day 9: Python for Biologists — Reading TP53_fasta.txt from Disk
# ==============================================================================

from pathlib import Path 

def parse_fasta_file(file_path: Path) -> dict:
    """Reads a FASTA file from a given file path and returns {header: sequence}."""
    sequences = {}
    current_header = None

    with open(file_path, 'r', encoding='utf-8') as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                current_header = line[1:]  # Strip '>'
                sequences[current_header] = []
            else:
                if current_header:
                    sequences[current_header].append(line.upper())

    return {header: "".join(seq_list) for header, seq_list in sequences.items()}


# ==================================================================
# Fetching the sequence from Disk 
# ==================================================================

downloads_folder = Path.home() / "Downloads"

# Exact path based on Windows File Explorer Details
fasta_path = downloads_folder / "TP53_fasta.txt"

print("==============================================================")
print(f"Reading file from: {fasta_path}")
print("==============================================================")

try:
    fasta_records = parse_fasta_file(fasta_path)
    print(f"Total Records Extracted: {len(fasta_records)}\n")

    for header, sequence in fasta_records.items():
        print(f"Header      : {header}")
        print(f"Length      : {len(sequence)} bp")
        print(f"First 60 bp : {sequence[:60]}...")
        print(f"Last 60 bp  : {sequence[-60:]}\n")
        print("-" * 74)

except FileNotFoundError:
    print(f"❌ Could not find {fasta_path}. Verify that the file is in Downloads.")