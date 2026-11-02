

# Day 05: Reading & Writing Real FASTA Files in Bioinformatics

# ==============================================================================
# 1. CREATING A DUMMY FASTA FILE (Simulating External Genomic Data)
# ==============================================================================
# In a real workflow, this file would be downloaded from NCBI / Ensembl.
# For practice we have created small sample sequence 

sample_fasta_content = """>seq1 | Escherichia coli K-12
ATGCGATCGATCGATCGATATTTGCTAG
>seq2 | Homo sapiens BRCA1 exon fragment
CCGCGGCGCGCGCGGAATTC
"""

# Write the sample data to a physical file on disk
with open("sample_genome.fasta", "w") as fasta_file:
    fasta_file.write(sample_fasta_content)

print("--- SAMPLE FASTA FILE CREATED SUCCESSFULLY ---")


# ==============================================================================
# 2. READING AND PARSING A FASTA FILE LINE-BY-LINE
# ==============================================================================
# Using the function from our Day 04 calculating GC content & AT content 

def calculate_gc(sequence):
    clean = sequence.strip().upper()
    if len(clean) == 0:
        return 0.0
    return ((clean.count("G") + clean.count("C")) / len(clean)) * 100


def calculate_at(sequence):
    clean = sequence.strip().upper()
    if len(clean) == 0:
        return 0.0
    return ((clean.count("A") + clean.count("T")) / len(clean)) * 100


current_header = ""
current_sequence = ""


print("\n--- READING AND ANALYZING 'sample_genome.fasta' ---")



# Open the file for reading ('r') safely
with open("sample_genome.fasta", "r") as file:
    for line in file:
        clean_line = line.strip()  # Remove newline characters (\n)
        
        if clean_line.startswith(">"):
            current_header = clean_line[1:]  # Strip the '>' symbol
            print(f"\nHeader Found: {current_header}")
        else:
            current_sequence = clean_line
            gc_val = calculate_gc(current_sequence)
            at_val = calculate_at(current_sequence)
            print(f"Sequence:     {current_sequence}")
            print(f"GC Content:   {gc_val:.2f}%")
            print(f"AT content: {at_val:.2f}%")



# ==============================================================================
# 3. WRITING A SUMMARY REPORT TO AN OUTPUT FILE
# ==============================================================================
# Saving calculated metrics into a structured report file

output_filename = "genomic_summary_report.txt"


with open(output_filename, "w") as report:
    report.write("=========================================\n")
    report.write("   GENOMIC SEQUENCE ANALYSIS REPORT      \n")
    report.write("=========================================\n\n")
    report.write(f"Source File: sample_genome.fasta\n")
    report.write("Status: Successfully Parsed and Analyzed.\n")

print(f"\nAnalysis complete! Results written to '{output_filename}'.")
