from Bio import SeqIO
from collections import Counter

# Read DNA sequence from FASTA file
fasta_file = "sample_sequences/sample.fasta"

record = SeqIO.read(fasta_file, "fasta")
dna_sequence = record.seq.upper()

# Validate DNA sequence
valid_bases = set("ATGC")

if not dna_sequence or not set(str(dna_sequence)).issubset(valid_bases):
    raise ValueError("Invalid or empty DNA sequence.")

# 1. Sequence information
print("\nGENE SEQUENCE ANALYSIS")
print("-" * 40)
print("Sequence ID:", record.id)
print("DNA Sequence:", dna_sequence)
print("Sequence Length:", len(dna_sequence))

# 2. Nucleotide composition
nucleotide_count = Counter(str(dna_sequence))
print("\nNucleotide Composition:")
for base in "ATGC":
    print(f"{base}: {nucleotide_count.get(base, 0)}")

# 3. GC content
gc_content = (
    (dna_sequence.count("G") + dna_sequence.count("C"))
    / len(dna_sequence)
) * 100

print("\nGC Content: {:.2f}%".format(gc_content))

# 4. Complement
print("\nComplement:", dna_sequence.complement())

# 5. Reverse complement
print("Reverse Complement:", dna_sequence.reverse_complement())

# 6. Translation
coding_sequence = dna_sequence[:len(dna_sequence) // 3 * 3]
protein_sequence = coding_sequence.translate()

print("\nProtein Sequence:", protein_sequence)
print("\nAnalysis completed successfully!")
