# Day 03: Conditionals and Loops for Biologists

# ==============================================================================
# 1. CONDITIONALS: IF / ELIF / ELSE (Gene Expression Classifier)
# ==============================================================================
gene_symbol = "BRCA1"
expression_fpkm = 12.4

print(f"--- GENE CLASSIFICATION: {gene_symbol} ---")

if expression_fpkm >= 10.0:
    print(f"{gene_symbol} is High Expression ({expression_fpkm} FPKM)")
elif expression_fpkm >= 2.0:
    print(f"{gene_symbol} is Moderate Expression ({expression_fpkm} FPKM)")
else:
    print(f"{gene_symbol} is Low/Unexpressed ({expression_fpkm} FPKM)")


# ==============================================================================
# 2. FOR LOOPS & CONDITIONALS (Scanning Sequencing Reads)
# ==============================================================================
# A batch of FASTQ reads from a sequencing run
sequencing_reads = ["ATGCGATC", "TGACTAAG", "ATGACCTC", "GGAATTCC", "ATGTTTGA"]

print("\n--- SCREENING READS FOR OPEN READING FRAMES ---")

# Automatically loop over each sequence in the list
for read in sequencing_reads:
    if read.startswith("ATG"):
        print(f"Valid Start Codon Found: {read}")
    else:
        print(f"No Start Codon:          {read}")


# ==============================================================================
# 3. COUNTING BASE FREQUENCIES (Base-by-Base Loop)
# ==============================================================================
dna_seq = "ATGCGATCGAT"
gc_count = 0

for base in dna_seq:
    if base == "G" or base == "C":
        gc_count += 1

gc_pct = (gc_count / len(dna_seq)) * 100
print(f"\nSequence: {dna_seq}")
print(f"Total GC Bases: {gc_count} / {len(dna_seq)} ({gc_pct:.1f}%)")