import argparse

parser = argparse.ArgumentParser(description="Parse GTF file and extract annotation information.")
parser.add_argument("--filepath1", "-f1", type=str, default="gencode.vM12.annotation_sample.gtf", help="Path to the GTF file to be parsed.")

args = parser.parse_args()
gtf_file1 = args.filepath1


def parse_gtf(filepath):
    annotation_data = []
    with open(filepath) as f:
        for line in f:
            if line.startswith("#"):
                continue 

            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue  
            attributes = {}
            for item in fields[8].split(";"):
                item = item.strip()
                if not item:
                    continue

                parts = item.split(" ", 1)
                key = parts[0]
                value = parts[1].strip().strip('"')
                attributes[key] = value

            annotation_data.append({
                # 1. seqname
                "seqname": fields[0],
                # 3. feature
                "feature": fields[2],
                # 4. start
                "start": int(fields[3]),
                # 5. end
                "end": int(fields[4]),
                # 7. strand
                "strand": fields[6],
                # 9. attributes of interest
                "gene_id": attributes.get("gene_id"),
                "gene_name": attributes.get("gene_name"),
                "transcript_id": attributes.get("transcript_id")
            })
    return annotation_data

gtf_data1 = parse_gtf(gtf_file1)

print(f"datatype of gtf_data1: {type(gtf_data1)}")
print(f"datatype of gtf_data1[0]: {type(gtf_data1[0])}")

print(f"First annotation entry: {gtf_data1[0]}")
print(f"feature: {gtf_data1[0]['feature']}")
print(f"gene_name: {gtf_data1[0]['gene_name']}")
print(f"start: {gtf_data1[0]['start']}")
