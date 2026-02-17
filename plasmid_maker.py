def read_fasta(filename):
    sequence = ""
    with open(filename, "r") as f:
        for line in f:
            if not line.startswith(">"):
                sequence += line.strip()
    return sequence


def write_fasta(filename, sequence):
    with open(filename, "w") as f:
        f.write(">Engineered_Plasmid\n")
        for i in range(0, len(sequence), 70):
            f.write(sequence[i:i+70] + "\n")


def find_ori(sequence, window=1000):
    min_skew = float("inf")
    ori_position = 0

    for i in range(0, len(sequence) - window, window):
        segment = sequence[i:i+window]
        g = segment.count("G")
        c = segment.count("C")

        if g + c == 0:
            continue

        skew = (g - c) / (g + c)

        if skew < min_skew:
            min_skew = skew
            ori_position = i

    return sequence[ori_position:ori_position+500]


def load_markers(filename):
    marker_dict = {}
    with open(filename, "r") as f:
        for line in f:
            if "|" not in line:
                continue
            parts = line.split("|")
            if len(parts) >= 2:
                name = parts[1].strip()
                marker_dict[name] = True
    return marker_dict


def parse_design(filename):
    enzymes = []
    markers = []

    with open(filename, "r") as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) != 2:
                continue

            label = parts[0].strip()
            value = parts[1].strip()

            if "site" in label.lower():
                enzymes.append(value)
            else:
                markers.append(value)

    return enzymes, markers


def remove_restriction_sites(sequence, enzymes):
    restriction_sites = {
        "EcoRI": "GAATTC",
        "BamHI": "GGATCC",
        "HindIII": "AAGCTT",
        "PstI": "CTGCAG",
        "KpnI": "GGTACC",
        "SacI": "GAGCTC",
        "SalI": "GTCGAC",
        "XbaI": "TCTAGA",
        "SmaI": "CCCGGG"
    }

    # ALWAYS remove EcoRI
    sequence = sequence.replace("GAATTC", "")

    for enzyme in enzymes:
        if enzyme in restriction_sites:
            site = restriction_sites[enzyme]
            sequence = sequence.replace(site, "")
        else:
            print("Warning:", enzyme, "not found")

    return sequence


def build_plasmid(sequence, ori_seq):
    return ori_seq + sequence


def main():
    input_file = "pUC19.fa"
    design_file = "Design_pUC19.txt"
    marker_file = "markers.tab"
    output_file = "Output.fa"

    genome_seq = read_fasta(input_file)

    enzymes, markers = parse_design(design_file)

    marker_dict = load_markers(marker_file)

    for m in markers:
        if m not in marker_dict:
            print("Warning: Marker", m, "not found in database")

    modified_seq = remove_restriction_sites(genome_seq, enzymes)

    ori_seq = find_ori(modified_seq)

    final_plasmid = build_plasmid(modified_seq, ori_seq)

    write_fasta(output_file, final_plasmid)

    print("Plasmid successfully generated.")


if __name__ == "__main__":
    main()
