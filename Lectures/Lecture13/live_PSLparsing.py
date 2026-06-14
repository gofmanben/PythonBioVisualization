# How to parse a PSL file

import argparse 

parser = argparse.ArgumentParser(description="Parse PSL file and extract alignment information.")
parser.add_argument("--filepath1", "-f1", type=str, default="../Week 4/BME163_Input_Data_5.psl", help="Path to the PSL file to be parsed.")

args = parser.parse_args()
psl_file1 = args.filepath1

# Define a function to parse the PSL file and return a list of dictionaries containing the fields of interest

def parse_psl(filepath):
    # Initialize an empty list to store the alignment data
    alignment_data = [] 
    with open(filepath) as f:
        for line in f:
            if line.startswith("#"):
                continue  # Skip header lines
            fields = line.strip().split("\t")
            if len(fields) < 21:
                continue  # Skip malformed lines that don't include all required fields
            alignment_data.append({
                # 14. tName
                "tName": fields[13],
                # 16. tStart
                "tStart": int(fields[15]),
                # 17. tEnd
                "tEnd": int(fields[16]),
                # 18. blockCount
                "blockCount": int(fields[17]),
                # 19. blockSizes
                "blockSizes": [int(x) for x in fields[18].rstrip(",").split(",")],
                # 21. tStarts
                "tStarts": [int(x) for x in fields[20].rstrip(",").split(",")]
            })
    return alignment_data

# Call the parsing function with the provided PSL file path and store the results in a variable

psl_data1 = parse_psl(psl_file1)

# Visualizing the parsed data structure

print(f"datatype of psl_data1: {type(psl_data1)}")
print(f"datatype of psl_data1[0]: {type(psl_data1[0])}")

# Visualizing the content of the first alignment entry and specific fields of interest

print(f"First alignment entry: {psl_data1[0]}")
print(f"tStart: {psl_data1[0]['tStart']}")
print(f"BlockSizes: {psl_data1[0]['blockSizes']}")
print(f"BlockSizes datatype: {type(psl_data1[0]['blockSizes'])}")

