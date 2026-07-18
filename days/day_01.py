# Day 01: Variables and Data Types in Python for Biologists

# ==============================================================================
# PYTHON VARIABLES: CORE CONCEPT
# ==============================================================================
# - Variables are used to store data values (they act as named containers).
# - Assignment is done using the equals sign (=) operator.
# - DYNAMIC TYPING: You do not need to explicitly declare a variable's type. 
#   Python automatically infers the data type based on the value assigned.


# ==============================================================================
# VARIABLE NAMING RULES & CONVENTIONS
# ==============================================================================
# - ALLOWED CHARACTERS: Can contain letters, numbers, and underscores (_).
# - STARTING CHARACTER: Must start with a letter or an underscore. 
#   It CANNOT start with a number.
# - CASE-SENSITIVITY: Variable names are case-sensitive. 
#   (e.g., 'my_var', 'My_Var', and 'MY_VAR' are entirely unique variables).
# - STYLE: The standard practice in Python is to use 'snake_case' 
#   (all lowercase letters with words separated by underscores).


# ==============================================================================
# PRIMARY DATA TYPES IN PYTHON
# ==============================================================================
# Python variables can dynamically hold different types of data, including:
#
# 1. NUMERIC TYPES:
#    - Integer: Whole numbers without a decimal point.
#    - Float: Numbers containing one or more decimals.
#
# 2. STRING TYPE:
#    - Text data enclosed in either single (') or double (") quotes.
#
# 3. SEQUENCE TYPES:
#    - List: An ordered, mutable (changeable) collection of items.
#    - Tuple: An ordered, immutable (unchangeable) collection of items.

# ==============================================================================
#  VARIABLE NAMING (Bioinformatics Ethics)
# ==============================================================================

# 1. Define the clean variables
organism = "Escherichia coli"
strain = "K-12"
substrain = "MG1655"
total_genes = 4288          
total_bp = 4641652          

pct_a = 24.7
pct_t = 23.6

# Calculate the ratio
ratio_at = pct_a / pct_t

# Package everything into the summary Tuple
ecoli_summary = (organism, strain, substrain, total_genes, total_bp, ratio_at)


# 2. Print Commands
print("--- E. COLI GENOMIC DATA DESCRIPTIONS ---")
print(f"Organism: {ecoli_summary[0]}")
print(f"Strain: {ecoli_summary[1]}")
print(f"Substrain: {ecoli_summary[2]}")
print(f"Total Genes: {ecoli_summary[3]}")
print(f"Total Base Pairs: {ecoli_summary[4]}")
print(f"Ratio of A to T: {ecoli_summary[5]:.2f}")

#String Variable Example
organism_name = "Escherichia coli"
strain_name = 'str. K-12 substr. MG1665'
print("DEFINITION: " + organism_name + " " + strain_name)

#Integar Variable Example 
number_of_genes = 4288
number_of_base_pairs = 4641652
print(f"Number of Genes: {number_of_genes}")
print(f"Number of Base Pairs: {number_of_base_pairs}")

#Float Varaible Example 
pct_a = 24.7
pct_t = 23.6
print(f"percentage of A: {pct_a}%")
print(f"percentage of T: {pct_t}%")

#List Varaible Example
percent_AGCT = [ pct_a, 26.0, 25.7, pct_t]
print(f"percentage of A,G,C,T: {percent_AGCT}")

# Computing ratios A/T and G/C
ratio_AT = pct_a / pct_t
ratio_GC = percent_AGCT[1] / percent_AGCT[2]
print(f"Ratio of A to T: {ratio_AT:.2f}")
print(f"Ratio of G to C: {ratio_GC:.2f}")

#tuple Variable Example 
ecoli_summary_2 = (organism_name, strain_name, number_of_genes, number_of_base_pairs, ratio_AT, ratio_GC)
print("\nFinal Packed Data Package:")
print(ecoli_summary_2)
 