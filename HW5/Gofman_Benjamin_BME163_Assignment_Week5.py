import matplotlib.pyplot as plt
import matplotlib.image as mplimg

import gzip # For reading gzipped genome FASTA files for BME263 extra credit
import math # For calculating information content and base heights

# Import the library
import argparse

# Remember to use 'BME163' as your style sheet. Do not use an absolute path.
plt.style.use('BME163')

# The four standard DNA nucleotides (bases): Adenine (A), Cytosine (C), Guanine (G), Thymine (T)
BASES = ['A', 'C', 'G', 'T']

# DNA base complement mapping used to compute reverse complements
COMPLEMENT = {
    'A': 'T',  # Adenine → Thymine
    'C': 'G',  # Cytosine → Guanine
    'G': 'C',  # Guanine → Cytosine
    'T': 'A',  # Thymine → Adenine
    'N': 'N'   # Unknown base remains unchanged
}

# Genomic positions relative to the splice site (position 0),
# spanning 10 base pairs (bp) upstream (-10) to 10 bp downstream (+10), total 21 positions
X_MIN = -10  # upstream boundary
X_MAX = 10   # downstream boundary
POSITIONS = list(range(X_MIN, X_MAX + 1))

# Constants representing 5' (donor) and 3' (acceptor) splice sites
SPLICE_5 = "5'"
SPLICE_3 = "3'"

# lecture10.py. Create the two sequence-logo panels using the assignment figure dimensions.
def make_panels(figureWidth, figureHeight, panelWidth, panelHeight):

    plt.figure(figsize=(figureWidth, figureHeight))

    panel1 = plt.axes([0.5/figureWidth, 0.3, panelWidth/figureWidth, panelHeight/figureHeight], frameon=True)
    panel2 = plt.axes([2.2/figureWidth, 0.3, panelWidth/figureWidth, panelHeight/figureHeight], frameon=True)

    return(panel1, panel2)

# lecture10.py. Apply shared axis formatting to both panels and save the final figure.
def finish_plot(panels, outFile, xmin, xmax, ymin, ymax):

    for panel in panels:
        panel.set_xlim(xmin, xmax)
        panel.set_xticks([xmin, xmin//2, 0, xmax//2, xmax])
        panel.set_xticklabels([str(xmin), str(xmin//2), '0', str(xmax//2), str(xmax)])

        panel.set_ylim(ymin, ymax)
        panel.set_yticks([ymin, (ymin + ymax) // 2, ymax])

        panel.set_xlabel('Distance to\nSplice Site')

        # Draw vertical reference line at position 0 (splice site)
        panel.axvline(0, color='black', linewidth=0.5, zorder=0)

    plt.savefig(outFile, dpi=600)

# lecture10.py. Plot the sequence logo by stacking scaled nucleotide images at each splice-site position.
def plot_images(panel, image_dict, heights):
    for i, position in enumerate(POSITIONS):
        x = position
        y_bottom = 0

        # Sort bases by height and draw smallest first so the tallest (most frequent) appears on top
        def base_sort_key(base):
            return (heights[i][base], base)

        # - Plot stack for each position. (Reminder, bases are sorted top -> bottom with the most frequent on top)
        sorted_by_height = sorted(BASES, key=base_sort_key)

        for base in sorted_by_height:
            height = heights[i][base]

            if height <= 0:
                continue

            panel.imshow(
                image_dict[base],
                extent=[x, x + 1, y_bottom, y_bottom + height],
                aspect='auto'
            )
            y_bottom += height

# lecture10.py. Parse command-line arguments for input files and options using argparse.
def runArgParser():
    # Create a parser
    parser = argparse.ArgumentParser()
    
    # Add an argument to detect from the command line.
    # The name after the “dash-dash” specifies the variable name to access
    parser.add_argument('--outFile','-o' ,type=str,action='store',help='output file')
    parser.add_argument('--seqFile', '-s', type=str, default='BME163_Input_Data_Week5.fasta', help='splice sequences fasta file for BME163')
    parser.add_argument('--AFile', '-A', type=str, default='A.png', help='A (Adenine) letter image')
    parser.add_argument('--TFile', '-T', type=str, default='T.png', help='T (Thymine) letter image')
    parser.add_argument('--GFile', '-G', type=str, default='G.png', help='G (Guanine) letter image')
    parser.add_argument('--CFile', '-C', type=str, default='C.png', help='C (Cytosine) letter image')
    parser.add_argument('--bme263', '-e', action='store_true', help='BME263 extra credit mode')
    parser.add_argument('--bedFile', '-b', type=str, default='BME163_Input_Data_Week5.bed', help='splice coordinates BED file for BME263')
    parser.add_argument('--genomeFile', '-g', type=str, default='Mus_musculus.GRCm38.dna.primary_assembly.fa.gz', help='genome fasta zip file for BME263')
    return parser

# - BME163: Read in splice sequences from BME163_Input_Data_Week5.fasta (in Files->AssignmentData).
def read_splice_fasta(seq_file, sequences):
    name = None
    seq_parts = []
    
    # - For 5' (left panel) and 3' (right panel) splice junctions:
    def add_sequence(name, sequence):
        if name.startswith(SPLICE_5):
            sequences[SPLICE_5].append(sequence)
        elif name.startswith(SPLICE_3):
            sequences[SPLICE_3].append(sequence)

    with open(seq_file) as f:
        for line in f:
            line = line.strip()
            if line == '':
                continue
            if line.startswith('>'):
                if name is not None:
                    add_sequence(name, ''.join(seq_parts))
                name = line[1:] # Remove '>' from the name
                seq_parts = []  # Reset sequence parts for the new sequence
            else:
                seq_parts.append(line.upper()) # Ensure sequence is uppercase for consistency

    # Add the last sequence after the loop ends
    if name is not None:
        add_sequence(name, ''.join(seq_parts))

    return sequences

# - BME263: Read in genome sequence from fasta file (ftp://ftp.ensembl.org/pub/release-87/fasta/mus_musculus/dna/Mus_musculus.GRCm38.dna.primary_assembly.fa.gz)
# - Links to an external site.. E.g. you could use wget to download. It may take several minutes to a half an hour to download this file.
def read_genome_fasta(genome_file):
    genome = {}
    chrom = None
    seq_parts = []

    with gzip.open(genome_file, 'rt') as f:
        for line in f:
            line = line.strip()
            if line == '':
                continue
            if line.startswith('>'):
                if chrom is not None: # Save the completed sequence for the previous chromosome before starting a new one
                    genome[chrom] = ''.join(seq_parts).upper()

                name = line[1:] # Remove '>' from the name
                # - convert chromosome names (1->chr1, MT -> chrM)
                first = name.split()[0] # Get the first part of the name before any spaces, which contains the chromosome identifier
                if first == 'MT':
                    chrom = 'chrM'  # MT dna:chromosome chromosome:GRCm38:MT:1:16299:1 REF → chrM (only for MT chromosome)
                else:
                    chrom = 'chr' + first # 1 dna:chromosome chromosome:GRCm38:1:1:195471971:1 REF → chr1 (for other chromosomes)
                
                print(f"Processing chromosome: {name} → {chrom}")
                seq_parts = [] # Reset sequence parts for the new chromosome
            else:
                seq_parts.append(line)

    if chrom is not None: # Save the last chromosome sequence after the loop ends
        genome[chrom] = ''.join(seq_parts).upper()

    return genome

# For BME263: Read in splice coordinates from BED file and extract sequences from the genome FASTA file, handling both 5' and 3' splice sites appropriately.
def read_splice_from_bed_and_genome(bed_file, genome_file, sequences):
    genome = read_genome_fasta(genome_file)  # - Read in genome sequence from fasta file, get mapping of chromosome names to sequences in a dictionary
    
    # - Read in Splice coordinates from BED file BME163_Input_Data_Week5.bed (also in Files->AssignmentData).
    with open(bed_file) as f:
        for line in f:
            line = line.strip()
            if line == '':
                continue
            # - First column is chromosome (already right format), second column is position, first position of 4th column is the Type is splice junction
            fields = line.split('\t')
            chrom = fields[0] # Chromosome name (e.g. "chr1", "chr2", ..., "chrM")
            position = int(fields[1]) # Splice site position (0-based coordinate from the BED file, which is the start of the splice site)
            splice_type = fields[3][0:2] # Extract the splice type (5' or 3') from the name field (e.g. "5'_30777507_0.0_5_0.45_11_0.0_nan_0_24947" or " 3'_43772594_5.0_3_0.19_16_5.0_nan_0_24948")

            # print(f"Processing splice site: {chrom}:{position} - {fields[3]} ({splice_type})")

            if chrom not in genome:
                continue

            # - Collect the sequence from 10bp before to 10bp after each splice junction
            seq = genome[chrom][position + X_MIN : position + X_MAX + 1]

            # Ensure sequence matches expected window size and has no unknown bases
            if len(seq) != len(POSITIONS) or 'N' in seq:
                continue

            if splice_type == SPLICE_3:
                rev_seq = ''
                for base in seq[::-1]: # - [BME263: Reverse complement all 3' sequences]
                    rev_seq += COMPLEMENT.get(base, 'N')
                sequences[SPLICE_3].append(rev_seq)
            elif splice_type == SPLICE_5:
                sequences[SPLICE_5].append(seq)

    return sequences

# - For each position from 0 to 20 bp, calculate the relative base frequency and Information content to determine Stack height and Base Height
def get_information_heights(sequences):
    height_list = []

    for i in range(len(POSITIONS)): # 21 positions from -10 to +10
        total = 0 # Total count of bases at this position across all sequences

        # Initialize counts for each base at this position to 0 in a dictionary.
        counts = {base: 0 for base in BASES} # {'A': 0, 'C': 0, 'G': 0, 'T': 0}
        # Initialize frequencies for each base at this position to 0.
        frequencies = {base: 0 for base in BASES} # {'A': 0, 'C': 0, 'G': 0, 'T': 0}
        
        for sequence in sequences:
            if len(sequence) > i:
                base = sequence[i]
                if base in counts:
                    counts[base] += 1
                    total += 1

        # Calculate the frequency of each base at this position (count of base / total counts) and store in a dictionary
        if total != 0:
            for base in BASES:
                frequencies[base] = counts[base] / total

        entropy = 0 # Calculate the entropy at this position using the formula: H = -Σ(p * log2(p)) for each base
        for base in BASES:
            p = frequencies[base]
            if p > 0:
                entropy += -p * math.log2(p)

        # Calculate the information content at this position using the formula: R = log2(4) - H, where log2(4) = 2 bits for DNA
        information_content = 2 - entropy 

        base_heights = {}
        for base in BASES:
            # Calculate the height of each base at this position by multiplying its frequency by the information content, and store in a dictionary
            base_heights[base] = frequencies[base] * information_content

        height_list.append(base_heights) # Append the dictionary of base heights for this position to the height_list

    return height_list

def main():
    figureWidth = 5
    figureHeight = 2
    panelWidth = 1.5
    panelHeight = 0.5

    panel1, panel2 = make_panels(figureWidth, figureHeight, panelWidth, panelHeight)

    parser = runArgParser()

    # Grab whatever the user typed in on the command line and store them
    args = parser.parse_args()

    # Access the values stored in the variables
    outFile=args.outFile
    seqFile=args.seqFile
    bedFile=args.bedFile
    genomeFile=args.genomeFile
    bme263Style = args.bme263

    if outFile is None:
        outFile = parser.prog.split('.')[0] + '.png'

    # - Divide splice junctions in 5' and 3'.
    sequences = {SPLICE_5 : [], SPLICE_3: []}

    if not bme263Style:
        sequences = read_splice_fasta(seqFile, sequences)
    else:
        sequences = read_splice_from_bed_and_genome(bedFile, genomeFile, sequences)

    # Calculate the information content and base heights for each position in the sequence logo.
    heights_5 = get_information_heights(sequences[SPLICE_5])
    heights_3 = get_information_heights(sequences[SPLICE_3])

    # Load letter images into a dictionary for easy access
    image_dict = {}
    for base in BASES:
        image_dict[base] = mplimg.imread(getattr(args, f"{base}File"))

    # Plot letters for 5' and 3' splice sites in their respective panels, using the calculated heights to scale the images.
    plot_images(panel1, image_dict, heights_5)
    plot_images(panel2, image_dict, heights_3)

    panel1.set_title(f"{SPLICE_5}SS")
    panel1.set_ylabel('Bits')

    panel2.set_title(f"{SPLICE_3}SS")
    panel2.set_yticklabels([])
    panel2.tick_params(axis='y', length=0) # Hide y-axis ticks for panel2

    finish_plot([panel1, panel2], outFile, X_MIN, X_MAX, 0, 2)

main()