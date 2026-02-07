from Bio import SeqIO
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML
print("All successful")

#2. Sequence Quality Analysis

record = SeqIO.read("rv0679c.fasta", "fasta")
print("The Sequence ID:", record.id)
print("The Sequence Description:", record.description)
print("Sequence:", record.seq)
print("Type of the seq record:", type(record))

print("The Length of the Amino acid:", len(record))

# Amino acid composition

sequence = str(record.seq)

aa_count = {}

for aa in sequence:
    aa_count[aa] = aa_count.get(aa, 0) + 1

print("Amino acid composition:")
for aa, count in sorted(aa_count.items()):
    print(f"{aa}: {count}")


#3. Sequence Filtering & Validation

if len(record.seq) < 50:
    print("Too short sequence")
else:
    print("Sequence is fine")

#4. Homology Search (BLAST)

"""
result_handle = NCBIWWW.qblast("blastp", "nr", record.seq)

with open("blast_results.xml", "w") as out_b:
    out_b.write(result_handle.read())

"""
print("BLAST search complete. Results saved to blast_results.xml")

with open("blast_results.xml") as b:
    blast_record = NCBIXML.read(b)

top_hit = blast_record.alignments[0]
top_hsp = top_hit.hsps[0]

#closest homolog

print("Closest homolog:")
print("Protein:", top_hit.hit_def)
print("Length:", top_hit.length)
print("E-value:", top_hsp.expect)
print("Identity:", top_hsp.identities, "/", top_hsp.align_length)
print("Percent identity:", (top_hsp.identities / top_hsp.align_length) * 100)

#Identify Conserved Regions

print("Query sequence:")
print(top_hsp.query)

print("Match:")
print(top_hsp.match)

print("Subject sequence:")
print(top_hsp.sbjct)

#Step 5: Functional Annotation

from Bio import SeqIO
record = SeqIO.read("rv0679c.fasta", "fasta")
print(record.id)
print(record.description)
print(len(record.seq))
print(record.seq)


#Predict: Function, Biological role, Organism relevance

#1) Chemically, the protein is predicted to be membrane‑associated, using hydrophobic regions to anchor in the cell envelope.  
#2) Biologically, it likely acts in host–pathogen interaction, helping the bacterium engage with host cells.  
#3) For the organism, it may be important in survival and infection, making it relevant to virulence.  



#Step 6: Biological Interpretation (Research Outcome)

#1)What does this sequence likely do?
#The sequence likely encodes a surface protein involved in adhesion or immune recognition.  

#2)Why do they think so?
# Researchers think so because its structure and location suggest roles in the cell envelope and host contact.

#3)What evidence supports their claim?
# Evidence comes from peptide studies and immune responses in TB patients, showing the protein is recognized and active during infection.