import argparse 

parser = argparse.ArgumentParser()
parser.add_argument("--pslFile1", "-p1", type=str, default="../BME163_Input_Data_Final_1.psl")
parser.add_argument("--pslFile2", "-p2", type=str, default="../BME163_Input_Data_Final_2.psl")
parser.add_argument("--gtfFile", "-g", type=str, default="../gencode.vM12.annotation.gtf")
parser.add_argument("--coordinates", "-c", type=str, default="chr7:45232000-45241000")
args = parser.parse_args()
pslFile1 = args.pslFile1
pslFile2 = args.pslFile2
gtfFile = args.gtfFile
window = args.coordinates

def parsePSL(filepath):
    alignment_data = [] 
    with open(filepath) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) < 21:
                continue
            alignment_data.append({
                "tName": fields[13],
                "tStart": int(fields[15]),
                "tEnd": int(fields[16]),
                "blockCount": int(fields[17]),
                "blockSizes": [int(x) for x in fields[18].rstrip(",").split(",")],
                "tStarts": [int(x) for x in fields[20].rstrip(",").split(",")]
            })
    return alignment_data

def parseGTF(filepath):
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
                "seqname": fields[0],
                "feature": fields[2],
                "start": int(fields[3]),
                "end": int(fields[4]),
                "strand": fields[6],
                "gene_id": attributes.get("gene_id"),
                "gene_name": attributes.get("gene_name"),
                "transcript_id": attributes.get("transcript_id")
            })
    return annotation_data

def filterPSL(pslData,window):
    chr, coord = window.split(":")
    winStart, winEnd = (int(x) for x in coord.split("-"))
    winStart -= 1
    def overlaps(start,end):
        return start < winEnd and end > winStart
    pslFiltered = []
    for read in pslData:
        if read["tName"] == chr and overlaps(read["tStart"],read["tEnd"]) == True:
            pslFiltered.append(read)
    return pslFiltered

def filterGTF(gtfData,window):
    chr, coord = window.split(":")
    winStart, winEnd = (int(x) for x in coord.split("-"))
    winStart -= 1
    def overlaps(start,end):
        return start < winEnd and end > winStart
    gtfFiltered = []
    for read in gtfData:
        if read["seqname"] == chr and overlaps(read["start"]-1,read["end"]) == True:
            gtfFiltered.append(read)
    return gtfFiltered

def checkOverlapPSL(read1,read2):
    return read1["tStart"] < read2["tEnd"] and read2["tStart"] < read1["tEnd"]

def checkOverlapGTF(read1,read2):
    return read1["tStart"]-1 < read2["tEnd"] and read2["tStart"]-1 < read1["tEnd"]

pslData1 = parsePSL(pslFile1)
pslData2 = parsePSL(pslFile2)
gtfData = parseGTF(gtfFile)

pslData1F = filterPSL(pslData1,window)
pslData2F = filterPSL(pslData2,window)
gtfDataF = filterGTF(gtfData,window)

check1 = checkOverlapPSL(pslData1F[0],pslData1F[1])
print(pslData1F[0]["tStart"],pslData1F[0]["tEnd"])
print(pslData1F[1]["tStart"],pslData1F[1]["tEnd"])
print(check1)

check2 = checkOverlapPSL(pslData2F[0],pslData2F[1])
print(pslData2F[0]["tStart"],pslData2F[0]["tEnd"])
print(pslData2F[1]["tStart"],pslData2F[1]["tEnd"])
print(check2)