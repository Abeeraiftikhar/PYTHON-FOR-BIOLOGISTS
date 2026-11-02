


# ==============================================================================
# Day 10: Python for Biologists — Multi-FASTA Parsing Project
# Project Name: TP53 Population Variant Analyzer
# ==============================================================================

from pathlib import Path 

def parse_fasta_file(file_path: Path) -> dict:
    """Reads a single or multi-record FASTA file and returns {header: sequence}."""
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



# ==============================================================================
# Execution (Targeting Multi-FASTA File)
# ==============================================================================



downloads_folder = Path.home() / "Downloads"

# Direct path to your Day 10 Multi-FASTA file
fasta_path = downloads_folder / "TP53_Multifasta.fasta"

print("==============================================================")
print(f"Reading multi-FASTA file from: {fasta_path}")
print("==============================================================\n")

try:
    fasta_records = parse_fasta_file(fasta_path)
    total_records = len(fasta_records)
    print(f"Total Records Extracted: {total_records}\n")

    for idx, (header, sequence) in enumerate(fasta_records.items(), start=1):
        seq_len = len(sequence)
        print(f"Record [{idx}/{total_records}]")
        print(f"Header      : {header}")
        print(f"Length      : {seq_len} bp")
        
        # Display full sequence if short, or slices if long transcript
        if seq_len <= 100:
            print(f"Sequence    : {sequence}\n")
        else:
            print(f"First 60 bp : {sequence[:60]}...")
            print(f"Last 60 bp  : {sequence[-60:]}\n")
            
        print("-" * 74)

except FileNotFoundError:
    print(f"❌ Could not find {fasta_path}. Verify the file name in Downloads.")


    # Save Multi-FASTA Analysis Output Directly to File
with open(downloads / "TP53_Summary_Output.txt", "w", encoding="utf-8") as out:
    records = parse_fasta_file(fasta_path)
    out.write(f"Total Records Extracted: {len(records)}\n\n")
    
    for h, s in records.items():
        preview = s if len(s) <= 100 else f"{s[:60]}...{s[-60:]}"
        out.write(f"Header: {h}\nLength: {len(s)} bp\nSeq   : {preview}\n\n")

print(f"✅ Saved to TP53_Summary_Output.txt")