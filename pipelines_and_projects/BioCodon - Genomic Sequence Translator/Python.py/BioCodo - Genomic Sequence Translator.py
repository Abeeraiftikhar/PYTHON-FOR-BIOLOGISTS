

# ==============================================================================
# Project 2: BioCodon: Genomic Sequence Translator
# Topic: Storing Key-Value Pairs for Genetic Code Translation
# Course: Python for Biologists  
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


# 2. Sample DNA Sequence _ Testing-Human Preproinsulin
dna_sequence = (
    "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCC"
    "GCAGCCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTACCTAGTGTGCGGGG"
    "AACGAGGCTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGACCTGCAGGTGGGGCAGGTGGA"
    "GCTGGGCGGGGGCCCTGGTGCAGGCAGCCTGCAGCCCTTGGCCCTGGAGGGGTCCCTGCAGAAGCGT"
    "GGCATTGTGGAACAATGCTGTACCAGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAG"
)


# 3. Translation Function Using Dictionary Lookup
def translate_dna(sequence: str) -> str:
    """
   
   Translates a DNA sequence into an amino acid sequence 
    using codon-to-amino-acid dictionary lookup.
    """
    sequence = sequence.upper()
    protein = []
    

    # Read in triplets 
    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i+3]
        
        # Use .get() to handle non-standard or degenerate bases safely
        amino_acid = GENETIC_CODE.get(codon, 'X')  # 'X' represents unknown/invalid codon
        
        # Stop translation if a stop codon (*) is encountered
        if amino_acid == '*':
            protein.append('*')
            break
            
        protein.append(amino_acid)
        
    return "".join(protein)



# 4. Run Execution & Display Results
protein_sequence = translate_dna(dna_sequence)

print("--- PROJECT 2: BIOCODON - GENOMIC SEQUENCE TRANSLATOR ---")
print(f"Input DNA Sequence : {dna_sequence}")
print(f"Translated Protein : {protein_sequence}")
