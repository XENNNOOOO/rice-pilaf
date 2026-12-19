NODE_A = 0
NODE_B = 1
SCORE = 2
SEPARATOR = " "
SPECIES_PREFIX_SEPARATOR = "."
HAS_HEADER = False

def filter_edges_to_file(STRING_file, threshold, output_dir):
    
    in_header = HAS_HEADER

    with open(STRING_file) as network, open(f"{output_dir}", "w+") as f:
        for row in network:
            row = row.rstrip()
            col = row.split(SEPARATOR)
            
            if in_header:
                in_header = False
                continue
            
            values = []
            values.append(remove_prefix(col[NODE_A], SPECIES_PREFIX_SEPARATOR))
            values.append(remove_prefix(col[NODE_B], SPECIES_PREFIX_SEPARATOR))
            values.append(col[SCORE])

            if int(col[SCORE]) < threshold:
                continue
            

            f.write("\t".join(values))
            f.write("\n")


def remove_prefix(string, separator):
    return string.split(separator)[1]

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "STRING_file",
        help="the stripped STRING network to be filtered.",
    )
    parser.add_argument(
        "threshold",
        type=int,
        help="the threshold to filter the value to. Designedfor values 150-999. Probably won't work with floats."
    )
    parser.add_argument(
        "output_dir", help="output directory for the filtered network."
    )

    args = parser.parse_args()

    filter_edges_to_file(args.STRING_file, args.threshold, args.output_dir)