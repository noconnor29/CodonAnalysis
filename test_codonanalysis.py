import csv
import tempfile
import unittest
import unittest.mock
from pathlib import Path

import codonanalysis as ca

MYC = ca.MYC_TAG
# Start tag, 2 codons (AAA GGG), Myc tag, stop codon
CODING = 'ATG' + 'AAAGGG' + MYC + 'TAA'


def reverseComplement(seq):
    return ''.join(ca.complement(ca.reverse(seq)))


class AnalyzeTests(unittest.TestCase):
    def test_coding_in_frame(self):
        original, transformed, orf, lenORF, frame, aminos = ca.analyze(
            CODING + '\n', True, 'ATG', MYC)
        self.assertEqual(original, CODING)
        self.assertEqual(transformed, CODING)
        self.assertEqual(orf, 'AAAGGG' + MYC + 'TAA')
        self.assertEqual(lenORF, 6 + len(MYC) + 3)
        self.assertEqual(frame, 'Sequence is in frame.')
        self.assertEqual(aminos, 'KG' + 'EQKLISEEDL' + '*')

    def test_coding_not_in_frame(self):
        seq = 'ATG' + 'AAAGG' + MYC + 'TAA'
        self.assertEqual(ca.analyze(seq, True, 'ATG', MYC)[4],
                         'Sequence is not in frame.')

    def test_antisense_with_trailing_newline(self):
        result = ca.analyze(reverseComplement(CODING) + '\n', False, 'ATG', MYC)
        self.assertEqual(result[1], CODING)
        self.assertEqual(result[5], 'KG' + 'EQKLISEEDL' + '*')

    def test_antisense_with_ambiguity_codes(self):
        result = ca.analyze('RY' + reverseComplement(CODING) + 'XZ', False, 'ATG', MYC)
        self.assertTrue(result[1].startswith('NN' + CODING))
        self.assertTrue(result[1].endswith('RY'))
        self.assertEqual(result[4], 'Sequence is in frame.')

    def test_lowercase_sequence(self):
        self.assertEqual(ca.analyze(CODING.lower(), True, 'ATG', MYC)[4],
                         'Sequence is in frame.')

    def test_tag_not_found(self):
        result = ca.analyze('ATGAAAGGGTAA', True, 'ATG', MYC)
        self.assertEqual(result[2], 'Stop sequence not found')
        self.assertEqual(result[4], 'Error: Tag not found in sequence.')

    def test_start_not_found(self):
        result = ca.analyze('CCC' + MYC + 'TAA', True, 'ATG', MYC)
        self.assertEqual(result[2], 'Start sequence not found')
        self.assertEqual(result[3], 'N/A')


class HelperTests(unittest.TestCase):
    def test_translate(self):
        self.assertEqual(''.join(ca.translate('ATGTGGTAA')), 'MW*')

    def test_translate_reads_backward_from_end(self):
        # Extra leading base is dropped; codons are aligned to the end
        self.assertEqual(''.join(ca.translate('CATGTGG')), 'MW')

    def test_transform_coding_is_identity(self):
        self.assertEqual(ca.transform(list('ACGT'), True), list('ACGT'))

    def test_transform_antisense(self):
        self.assertEqual(''.join(ca.transform(list('AACG'), False)), 'CGTT')

    def test_parse_header_keeps_non_word_characters(self):
        header = '>Sample_Name=AB-12 Chromat_id=1.2 Read_id=R_3 Version=1 Length=900\n'
        self.assertEqual(ca.parseHeader(header), {
            'Sample_Name': 'AB-12', 'Chromat_id': '1.2', 'Read_id': 'R_3',
            'Version': '1', 'Length': '900',
        })

    def test_parse_header_missing_field_does_not_shift_columns(self):
        header = 'Sample_Name=S1 Read_id=R1 Length=900'
        parsed = ca.parseHeader(header)
        self.assertEqual(parsed['Chromat_id'], '')
        self.assertEqual(parsed['Read_id'], 'R1')
        self.assertEqual(parsed['Length'], '900')

    def test_default_start_tag(self):
        self.assertTrue(ca.START_TAG)


class InputTests(unittest.TestCase):
    def test_get_start_uppercases(self):
        with unittest.mock.patch('builtins.input', return_value=' atg '):
            self.assertEqual(ca.getStart(), 'ATG')

    def test_get_start_default(self):
        with unittest.mock.patch('builtins.input', return_value=''):
            self.assertEqual(ca.getStart(), ca.START_TAG)

    def test_get_tag_uppercases_and_default(self):
        with unittest.mock.patch('builtins.input', return_value='gaac'):
            self.assertEqual(ca.getTag(), 'GAAC')
        with unittest.mock.patch('builtins.input', return_value=''):
            self.assertEqual(ca.getTag(), MYC)


class ProcessFilesTests(unittest.TestCase):
    def test_writes_aligned_csv(self):
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, 'a.seq').write_text(
                '>Sample_Name=AB-12 Read_id=R1 Length=54\n' + CODING + '\n')
            outfile = ca.processFiles(tmp, True, 'ATG', MYC)
            with open(outfile, newline='') as f:
                rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(row['Source File'], 'a.seq')
        self.assertEqual(row['Sample_Name'], 'AB-12')
        self.assertEqual(row['Chromat_id'], '')
        self.assertEqual(row['Read_id'], 'R1')
        self.assertEqual(row['In Frame'], 'Sequence is in frame.')
        self.assertEqual(row['Amino Seq'], 'KGEQKLISEEDL*')


SAMPLE_FILE = Path(__file__).parent / 'samples' / \
    'sample1.seq'
# Myc tag as it appears in the sample read (ATG instead of ATT -> I to M)
SAMPLE_TAG = 'GAACAAAAGCTTATGTCTGAAGAGGACTTG'


@unittest.skipUnless(SAMPLE_FILE.exists(), 'local sample file not available')
class SampleFileTests(unittest.TestCase):
    def test_header(self):
        row = ca.processFile(SAMPLE_FILE, True, 'ATG', SAMPLE_TAG)
        self.assertEqual(row['Sample_Name'], '169BUD1Run2_pCTcon_Seq')
        self.assertEqual(row['Chromat_id'], '15340984')
        self.assertEqual(row['Read_id'], '15199968')
        self.assertEqual(row['Version'], '1')
        self.assertEqual(row['Length'], '961')
        self.assertEqual(len(row['Original Seq']), 961)

    def test_translation_ends_with_tag(self):
        row = ca.processFile(SAMPLE_FILE, True, 'ATG', SAMPLE_TAG)
        self.assertTrue(row['Amino Seq'].endswith('GQGTRLEIKEQKLMSEEDL*'))

    def test_antisense_does_not_crash(self):
        row = ca.processFile(SAMPLE_FILE, False, 'ATG', SAMPLE_TAG)
        self.assertEqual(len(row['Transformed Seq']), 961)


if __name__ == '__main__':
    unittest.main()
