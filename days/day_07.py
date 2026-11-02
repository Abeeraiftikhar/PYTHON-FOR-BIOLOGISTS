

# ==============================================================================
# Day 7: Python for Biologists — Full Sequence Translation & Reading Frames
# Dataset: Real Human Insulin (INS) Gene CDS Fragment (NCBI: NM_000207.3)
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


# 2. Raw DNA sequence of the human insulin gene (INS) coding sequence (CDS) fragment
#Raw Fasta Input (NM_000207.3)
raw_fasta = """>NM_000207.3 Homo sapiens insulin (INS), transcript variant 1, mRNA
AGCCCTCCAGGACAGGCTGCATCAGAAGAGGCCATCAAGCAGATCACTGTCCTTCTGCCATGGCCCTGTG
GATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCCGCAGCCTTTGTGAAC
CAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTACCTAGTGTGCGGGGAACGAGGCTTCTTCTACA
CACCCAAGACCCGCCGGGAGGCAGAGGACCTGCAGGTGGGGCAGGTGGAGCTGGGCGGGGGCCCTGGTGC
AGGCAGCCTGCAGCCCTTGGCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAACAATGCTGTACC
AGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAGACGCAGCCCGCAGGCAGCCCCACACCCG
CCGCCTCCTGCACCGAGAGAGATGGAATAAAGCCCTTGAACCAGC"""


# 3. Clean Fasta Header and Concatenate Sequence Lines
lines = raw_fasta.strip().split("\n")
header = lines[0]
dna_sequence = "".join(line.strip() for line in lines[1:]).upper()


# 4. Translation Function
def translate_frame(sequence: str, frame_offset: int) -> dict:
    """Translates sequence for a given frame offset (0, 1, or 2)."""
    protein = []
    has_start = False
    
    for i in range(frame_offset, len(sequence) - 2, 3):
        codon = sequence[i:i+3]
        amino_acid = GENETIC_CODE.get(codon, 'X')
        
        if amino_acid == 'M' and not has_start:
            has_start = True
            
        if amino_acid == '*':
            protein.append('*')
            break 
            
        protein.append(amino_acid)
        
    return {
        "protein": "".join(protein),
        "has_start": has_start,
        "length": len(protein)
    }



# 5. Run & Display Results
print("==========================================================================")
print(f"HEADER: {header}")
print(f"Sequence Length: {len(dna_sequence)} bp")
print("==========================================================================\n")


for frame in range(3):
    res = translate_frame(dna_sequence, frame_offset=frame)
    print(f"--- Forward Frame {frame + 1} ---")
    print(f"Protein Output : {res['protein']}")
    print(f"Contains Start (M): {res['has_start']} | Length: {res['length']} aa\n")