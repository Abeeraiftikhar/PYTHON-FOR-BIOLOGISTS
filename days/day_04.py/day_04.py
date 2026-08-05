# Day 04: Custom Functions and Sequence Parsing for Biologists

# ==============================================================================
# 1. DEFINING A CUSTOM BIOINFORMATICS FUNCTION
# ==============================================================================
# A reusable tool that calculates GC Content percentage for any sequence input

def calculate_gc_content(dna_sequence):
    """Calculates and returns the GC percentage of a DNA sequence."""
    dna_clean = dna_sequence.strip().upper()
    
    # 1. Check for empty string FIRST to avoid ZeroDivisionError
    if len(dna_clean) == 0:
        return 0.0

    # 2. Perform calculations (all indented inside the function!)
    g_count = dna_clean.count("G")
    c_count = dna_clean.count("C")
    gc_count = g_count + c_count
    
    gc_percentage = (gc_count / len(dna_clean)) * 100
    return gc_percentage


# Test the function on different genes
gene_a = "ATGCGATCGATCGATCGATATTTGCTAG"
gene_b = "CCGCGGCGCGCGCG"

print("--- TESTING CUSTOM GC CALCULATOR FUNCTION ---")
print(f"GC Content of Gene A: {calculate_gc_content(gene_a):.2f}%")
print(f"GC Content of Gene B: {calculate_gc_content(gene_b):.2f}%")

# ==============================================================================
# 2. FUNCTION WITH MULTIPLE OUTPUTS (DNA Translation & Metrics)
# ==============================================================================
# A function that takes a raw sequence and returns both RNA and its length

def process_dna(sequence):
    clean_seq = sequence.strip().upper()
    rna_transcription = clean_seq.replace("T", "U")
    seq_len = len(clean_seq)
    
    return rna_transcription, seq_len

# Unpack the multiple returned values
my_dna = "atgctagctagctag"
rna_seq, length = process_dna(my_dna)

print("\n--- DNA PROCESSING FUNCTION ---")
print(f"Original DNA: {my_dna}")
print(f"Transcribed RNA: {rna_seq}")
print(f"Sequence Length: {length}") 

# ==============================================================================
# 3. SIMULATED FASTA PARSER (Combining Functions + Loops + FASTA Data)
# ==============================================================================
# FASTA records start with '>' for header lines, followed by sequence lines

fasta_records = [
    ">seq1 | Escherichia coli K-12",
    "ATGCGATCGATCGATCGATATTTGCTAG",
    ">seq2 | Homo sapiens BRCA1 exon fragment",
    "CCGCGGCGCGCGCGGAATTC"
]

print("\n--- PARSING FASTA DATA ---")

for line in fasta_records:
    # Check if the line is a header
    if line.startswith(">"):
        print(f"\nHeader: {line[1:]}") # Strip the '>' character
    else:
        # It's a sequence line, run our custom function on it
        gc_val = calculate_gc_content(line)
        print(f"Sequence: {line}")
        print(f"Computed GC Content: {gc_val:.2f}%")