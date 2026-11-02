
# Day 02: Working with Strings and Lists in Bioinformatics

# ==============================================================================
# 1. STRING METHODS (Analyzing a Gene Sequence)
# ==============================================================================

gene_seq = "ATGCGATCGATCGATCGATATTTGCTAG"
print(f"gene-seq : {gene_seq}")


#Find the length of the gene sequence
seq_length = len(gene_seq)
print(f"Length of the gene sequence:{seq_length}")

#Find the number of occurrences of "ATG" in the gene sequence
atg_count = gene_seq.count("ATG")      
print(f"Number of occurence of 'ATG' :{atg_count}")

#Calculate specific bases for the GC content Calculation
g_count = gene_seq.count("G")
c_count = gene_seq.count("C")
Total_bases = seq_length
gc_content = (g_count +c_count)/Total_bases* 100
print(f"gc count :{gc_content:.2f}%")

#Simulate Transcription by replacing T with U
rna_seq = gene_seq.replace("T", "U")
print(f"rna_seq ; {rna_seq}")


# ==============================================================================
# 2. STRING SLICING (Extracting Features)
# ==============================================================================
# Syntax is [start:stop]. Python stops ONE index before the stop number.

#Extract the first three bases of the gene sequence (start codon)
start_codon = gene_seq[0:3]
print (f" Start codon: {start_codon}")

#Extract last three bases of the gene sequence (stop codon)
stop_codon = gene_seq[-3:]
print(f"Stop_codon: {stop_codon}")


# ==============================================================================
# 3. LIST OPERATIONS (Managing Multiple Samples)
# ==============================================================================
# Imagine these are RNA-seq expression levels (FPKM) for a specific gene

expression_levels = [5.2, 3.8, 6.1, 4.5, 7.0]
print(f"Expression levels: {expression_levels}")

#Calculate the average expression level
average_expression = sum(expression_levels) / len(expression_levels)
print(f"Average expression level: {average_expression:.2f}")

#A new sample came in lab . Let's add it to the list of expression levels
new_sample = 8.2
expression_levels.append(new_sample)
print(f"Updated expression levels: {expression_levels}")

#Sort the expression from lowest to highest
expression_levels.sort()
print(f"expression levels sorted : {expression_levels}")

#Find the lowest and highest value using indexing
lowest_expression = expression_levels[0]
highest_expression = expression_levels[-1]
print(f"lowest_xpression_level ; {lowest_expression}")
print(f"highest_expression_level :{highest_expression}")

