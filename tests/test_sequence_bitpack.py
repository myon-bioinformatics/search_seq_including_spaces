"""Independent wire format checks for simple DNA/RNA/protein bitpacking."""
import random
import unittest
import zlib

from seqlib.sequence_bitpack import pack_sequence, unpack_sequence


class SequenceBitpackTests(unittest.TestCase):
    ALPHABETS = {
        "dna": "ACGT",
        "rna": "ACGU",
        "protein": "ACDEFGHIKLMNPQRSTVWY",
    }

    def test_exact_roundtrip_for_all_alphabets_and_lengths(self):
        rng = random.Random(12)
        for kind, alphabet in self.ALPHABETS.items():
            width = 2 if kind != "protein" else 5
            for length in (0, 1, 2, 3, 4, 7, 8, 11, 100, 1000):
                with self.subTest(kind=kind, length=length):
                    seq = "".join(rng.choice(alphabet) for _ in range(length))
                    data = pack_sequence(seq, kind)
                    self.assertEqual(data[:4], b"SQS1")
                    self.assertEqual(len(data), 13 + (length*width + 7)//8)
                    self.assertEqual(unpack_sequence(data, expected_kind=kind), (kind, seq))
                    self.assertEqual(data, pack_sequence(seq, kind))

    def test_bitwise_example_and_real_reduction_over_ascii(self):
        dna = "ACGT" * 250
        dna_data = pack_sequence(dna, "dna")
        self.assertEqual(dna_data[13:14], b"\x1b")
        self.assertLess(len(dna_data), len(dna.encode("ascii")) // 2)
        protein = "ACDEFGHIKLMNPQRSTVWY" * 50
        protein_data = pack_sequence(protein, "protein")
        self.assertLess(len(protein_data), len(protein.encode("ascii")))
        self.assertEqual(unpack_sequence(protein_data), ("protein", protein))

    def test_ambiguous_lowers_and_gaps_rejected_not_normalized(self):
        for seq, kind in (("ACNT", "dna"), ("acgt", "dna"), ("A-GT", "dna"),
                          ("ACXT", "rna"), ("AA*", "protein"), ("AX", "protein"),
                          ("☀", "dna")):
            with self.subTest(seq=seq, kind=kind), self.assertRaises(ValueError):
                pack_sequence(seq, kind)
        with self.assertRaises(ValueError):
            pack_sequence("ACGT", "guess")
        with self.assertRaises(TypeError):
            pack_sequence(b"ACGT", "dna")

    def test_wrong_version_kind_crc_length_and_tail(self):
        original = pack_sequence("ACG", "dna")
        examples = [
            b"",
            b"wrong",
            b"BAD1" + original[4:],
            original[:4] + b"\xff" + original[5:],
            original[:5] + (100).to_bytes(4, "big") + original[9:],
            original[:-1],
            original + b"\x00",
            original[:9] + b"\x00\x00\x00\x00" + original[13:],
            original[:-1] + bytes([original[-1] | 1]),  # last padding bit is invalid
        ]
        for item in examples:
            with self.subTest(item=item), self.assertRaises(ValueError):
                unpack_sequence(item)
        with self.assertRaises(ValueError):
            unpack_sequence(original, expected_kind="rna")

        # A 5-bit unused code (31) is never an implicit ambiguous amino acid.
        protein = pack_sequence("A", "protein")
        with self.assertRaises(ValueError):
            unpack_sequence(protein[:-1] + b"\xf8")

    def test_large_limit_keeps_intended_bounded_processing(self):
        with self.assertRaises(ValueError):
            pack_sequence("A" * 1_000_001, "dna")


if __name__ == "__main__":
    unittest.main()
