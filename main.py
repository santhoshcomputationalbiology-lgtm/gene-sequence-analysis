from Bio.Seq import Seq
from collections import Counter

# Sample DNA sequence
dna_sequence = Seq("ATGCGTACGTAGCTAGCTAG")

# Sequence length
sequence_length = len(dna_sequence)

# Nucleotide composition
nucleotide_count = Counter(str(dna_sequence))

# GC content
gc_content = (
    (dna_sequence.count("G") + dna_sequence.count("C"))
    / sequence_length
) * 100

# Complementary sequence
complement = dna_sequence.complement()

# Reverse complementary sequence
reverse_complement = dna_sequence.reverse_complement()

# DNA to protein translation
protein_sequence = dna_sequence.translate()

# Display results
print("GENE SEQUENCE ANALYSIS")
print("-" * 35)
print("DNA Sequence:", dna_sequence)
print("Sequence Length:", sequence_length)
print("Nucleotide Composition:", nucleotide_count)
print("GC Content: {:.2f}%".format(gc_content))
print("Complement:", complement)
print("Reverse Complement:", reverse_complement)
print("Protein Sequence:", protein_sequence)
