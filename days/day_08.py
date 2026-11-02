


# ==============================================================================
# Day 8: Python for Biologists — Reverse Complement & 6-Frame ORF Analysis
# Dataset: Real Human Insulin (INS) mRNA (NCBI Accession: NM_000207.3)
# ==============================================================================



# 1. Standard Genetic Code Mapping (Codon -> Amino Acid)
GENETIC_CODE = {
    # Phenylalanine & Leucine
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',

    # Isoleucine & Methionine (Start)
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',

    # Valine
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',

    # Serine
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'AGT': 'S', 'AGC': 'S',

    # Proline
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',

    # Threonine
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',

    # Alanine
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',

    # Tyrosine & Stop Codons
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',

    # Histidine & Glutamine
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',

    # Asparagine & Lysine
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',

    # Aspartic Acid & Glutamic Acid
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',

    # Cysteine, Tryptophan, & Arginine
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGA': 'R', 'AGG': 'R',

    # Glycine
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
}



# 2. Raw FASTA Input (NCBI Accession: NM_000207.3)
raw_fasta = """>NM_000207.3 Homo sapiens insulin (INS), transcript variant 1, mRNA
AGCCCTCCAGGACAGGCTGCATCAGAAGAGGCCATCAAGCAGATCACTGTCCTTCTGCCATGGCCCTGTG
GATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCCGCAGCCTTTGTGAAC
CAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTACCTAGTGTGCGGGGAACGAGGCTTCTTCTACA
CACCCAAGACCCGCCGGGAGGCAGAGGACCTGCAGGTGGGGCAGGTGGAGCTGGGCGGGGGCCCTGGTGC
AGGCAGCCTGCAGCCCTTGGCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAACAATGCTGTACC
AGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAGACGCAGCCCGCAGGCAGCCCCACACCCG
CCGCCTCCTGCACCGAGAGAGATGGAATAAAGCCCTTGAACCAGC"""



# Clean Header & Extract Sequence
lines = raw_fasta.strip().split('\n')
header = lines[0]
dna_sequence = "".join(line.strip() for line in lines[1:]).upper()



# 3. Function to compute Reverse Complement
def get_reverse_complement(sequence: str) -> str:
    """Returns the reverse complement of DNA sequence."""
    complement_map = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
    return "".join(complement_map.get(base, 'N') for base in reversed(sequence))



# 4. Translate function 
def translate_sequence(sequence: str, frame_offset: int) -> dict:
    """Translate sequence for a given frame offset (0, 1, or 2)."""
    protein = []
    has_start = False

    for i in range(frame_offset, len(sequence) - 2, 3):
        codon = sequence[i:i+3]
        amino_acid = GENETIC_CODE.get(codon, 'X')

        if amino_acid == 'M' and not has_start:
            has_start = True

        if amino_acid == '*':
            protein.append('*')
            break  # Stop translation at stop codon

        protein.append(amino_acid)




    protein_str = "".join(protein)
    return {
        "protein": protein_str,
        "has_start": has_start,
        "length": len(protein)
    }



# 5. Execute 6-Frames analysis
def analyze_6_reading_frames(dna_seq: str):
    rev_dna_seq = get_reverse_complement(dna_seq)
    results = {}



    # Forward frames (+1, +2, +3)
    for frame in range(3):
        frame_name = f"+{frame + 1}"
        results[frame_name] = translate_sequence(dna_seq, frame_offset=frame)


    
        
    # Reverse Frames (-1, -2, -3)
    for frame in range(3):
        frame_name = f"-{frame + 1}"
        results[frame_name] = translate_sequence(rev_dna_seq, frame_offset=frame)
        
    return results



# 6. Output Summary
print("==========================================================================")
print(f"HEADER: {header}")
print(f"Sequence Length: {len(dna_sequence)} bp")
print("==========================================================================\n")



all_frames = analyze_6_reading_frames(dna_sequence)

longest_frame = None
max_length = 0



for frame_label, res in all_frames.items():
    print(f"--- Frame {frame_label} ---")
    print(f"Protein Output : {res['protein']}")
    print(f"Contains Start (M): {res['has_start']} | Length: {res['length']} aa\n")
    
    if res['has_start'] and res['length'] > max_length:
        max_length = res['length']
        longest_frame = (frame_label, res['protein'])

        

print("==========================================================================")
if longest_frame:
    print(f" LONGEST VALID ORF FOUND: Frame {longest_frame[0]}")
    print(f"Length: {max_length} aa")
    print(f"Sequence: {longest_frame[1]}")
else:
    print("No valid ORF with start codon found.")
print("==========================================================================")