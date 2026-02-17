from plasmid_maker import read_fasta

output = read_fasta("Output.fa")

assert "GAATTC" not in output

print("Test passed: EcoRI removed.")
