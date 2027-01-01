import sys
import re
import csv
import os.path
from pathlib import Path
from dotenv import load_dotenv
load_dotenv()

"""Functions"""
def main():
    sourceLocation = (input('Enter path to .seq files: ').replace("'",""))
    # TESTING ONLY
    #sourceLocation = str(TEST_SOURCE_FILES)
    print(str(sourceLocation))
    menu()
    isCoding = getOrientation()
    startSeqDNA = getStart()
    stopSeqDNA = getTag()
    outfile = processFiles(sourceLocation, isCoding, startSeqDNA, stopSeqDNA)
    print('\nResults: ' + outfile)

def menu():
    print('Strand Orientation:')
    print('    1 -- Coding/Sense')
    print('    2 -- Non-Coding/Antisense\n')
    print('All strands in a batch are processed with same orientation.\n')

def getOrientation():
    while True:
        selection = input('Please select the number representing the orientation: ')
        if selection not in ('1', '2'):
            for i in range(5): print('\n')
            print('\n' + '>>> ' + str(selection) + ' is not a valid option. ' \
                'Please enter either 1 or 2. <<<\n')
            menu()
        elif selection == '1':
            return True
        elif selection == '2':
            return False

def getStart():
    tag = input("Enter Nucleotides of Start Sequence. Press [Enter] for '" + START_TAG +"': ")
    tag = tag.strip().upper()
    if tag == '':
        return START_TAG
    else:
        return tag

def getTag():
    tag = input('Enter Nucleotides of Tag. Press [Enter] for Myc-tag: ')
    tag = tag.strip().upper()
    if tag == '':
        return MYC_TAG
    else:
        return tag

def findFirst(sequence, target, forward=True, index=0):
    if forward == True:
        position = sequence.find(target, index) # returns index of lowest occurence of substring
        if (position != -1):
            return int(position)
        else:
            return "\'" + target + "\' not found in sequence."
    elif forward == False:
        rposition = sequence.rfind(target, 0, index) # returns index of highest occurence of substring
        if (rposition != -1):
            return int(rposition)
        else:
            return "\'" + target + "\' not found in sequence."

def lookupAA(codon: str):
    aminoAcid = dna2amino.get(codon, 'Z')
    return aminoAcid

def translate(dnaSequence, index=0):
    seqCodonList = [dnaSequence[i:i+3] for i in range((len(dnaSequence)-3), index-1, -3)]
    aaList = []
    for codon in seqCodonList:
        aaList.insert(0, lookupAA(''.join(codon)))
    return aaList

def reverse(input):
    return list(reversed(input))

def complement(input):
    inputComplement = []
    for base in input:
        # Unrecognized characters become 'N' rather than None, which would break ''.join()
        inputComplement.append(baseComplement.get(base, 'N'))
    return inputComplement

def transform(sequence, isCoding):
    if not isCoding:
        return complement(reverse(sequence))
    else:
        return sequence

def inFrame(sequence):
    if 'not found' in sequence:
        return 'Error: Tag not found in sequence.'
    elif len(sequence) % 3 == 0:
        return 'Sequence is in frame.'
    else:
        return 'Sequence is not in frame.'

def aa2dna(string):
    stringDNAlist = []
    key_list = list(dna2amino.keys())
    val_list = list(dna2amino.values())
    for i in string:
        val = val_list.index(i)
        stringDNAlist.append(key_list[val])
    return ''.join(stringDNAlist)

def outFilePath(path):
    return (path + '/results_' + os.path.basename(path) + '.csv')

def parseHeader(line):
    """Map 'key=value' pairs in a .seq header line onto HEADER_FIELDS (case-insensitive)."""
    pairs = {key.lower(): value for key, value in re.findall(r'(\w+)=(\S*)', line)}
    return {field: pairs.get(field.lower(), '') for field in HEADER_FIELDS}

def processFile(file, isCoding, startSeqDNA, stopSeqDNA):
    with Path(file).open('r') as f:
        data = f.readlines()
    row = {'Source File': os.path.basename(file)}
    """extract attributes from 1st line"""
    row.update(parseHeader(data[0]))
    """process sequence from 2nd line"""
    row.update(zip(RESULT_FIELDS, analyze(data[1], isCoding, startSeqDNA, stopSeqDNA)))
    return row

def processFiles(path, isCoding, startSeqDNA, stopSeqDNA):
    outfile = outFilePath(path)
    with open(outfile, 'w', newline='') as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=OUTPUT_FIELDS)
        writer.writeheader()
        for file in Path(path).glob('*.seq'):
            writer.writerow(processFile(file, isCoding, startSeqDNA, stopSeqDNA))
    return outfile

def analyze(sequence: str, isCoding, startSeqDNA, stopSeqDNA):
    seqDNA = sequence.strip().upper()
    transformedDNA = transform(list(seqDNA), isCoding)
    """Find index of start, end tag; generate ORF"""
    stopIndex = findFirst(''.join(transformedDNA), stopSeqDNA, True, 0)
    if type(stopIndex) == int:
        """find where start tag begins"""
        startIndex = findFirst(''.join(transformedDNA), startSeqDNA, False, stopIndex)
        if type(startIndex) == int:
            """ORF starts immediately after start tag through stop codon"""
            orf = ''.join(transformedDNA)[(startIndex+len(startSeqDNA)):(stopIndex+len(stopSeqDNA)+3)]
            lenORF = len(orf)
        else:
            orf = 'Start sequence not found'
            lenORF = 'N/A'
    else:
        startIndex = 'Stop sequence not found'
        orf = 'Stop sequence not found'
        lenORF = 'N/A'

    """Create encoded amino acid sequence"""
    if 'not found' in orf:
        aminos = 'Tag not found in sequence.'
    else:
        aminos = ''.join(translate(orf))
    return [seqDNA, ''.join(transformedDNA), orf, lenORF, inFrame(orf), aminos]

"""Variables"""
dna2amino = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M',
    'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
    'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
    'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q',
    'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
    'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
    'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
    'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
    'TAC':'Y', 'TAT':'Y', 'TAA':'*', 'TAG':'*',
    'TGC':'C', 'TGT':'C', 'TGA':'*', 'TGG':'W',
}
# Includes IUPAC ambiguity codes so antisense processing handles them
baseComplement = {
    'A':'T', 'C':'G', 'G':'C', 'T':'A', 'N':'N',
    'R':'Y', 'Y':'R', 'K':'M', 'M':'K', 'S':'S', 'W':'W',
    'B':'V', 'V':'B', 'D':'H', 'H':'D',
}
MYC_TAG = 'GAACAAAAGCTTATTTCTGAAGAGGACTTG'
HEADER_FIELDS = ['Sample_Name', 'Chromat_id', 'Read_id', 'Version', 'Length']
RESULT_FIELDS = ['Original Seq', 'Transformed Seq', 'ORF', 'ORF Base Count',
                 'In Frame', 'Amino Seq']
OUTPUT_FIELDS = ['Source File'] + HEADER_FIELDS + RESULT_FIELDS
''' Define common variables in .env file rather than here'''
START_TAG = (os.environ.get("START_TAG") or 'ATG').strip().upper()
TEST_SOURCE_FILES = os.environ.get("TEST_SOURCE_FILES")

"""Process"""
if __name__ == "__main__":
    main()

'''
To-do:
  - remove ORF base count in results. Can be calculated after if needed.
'''
