# Reversible DNA/RNA/protein residue packing (SQS1)

SSIS owns **domain-specific** sequence representation; it does not
need to reimplement a text alphabet codec or a compression engine.

Use `seqlib.sequence_bitpack.pack_sequence(sequence, kind)` and
`unpack_sequence(packed, expected_kind=...)` for exact reversible data.
`kind` is one of `dna`, `rna` and `protein`.
This is a *raw plain sequence*, **not a FASTA header** or PDB model:

~~~python
from seqlib.sequence_bitpack import pack_sequence, unpack_sequence

packed = pack_sequence("ACGT" * 250, "dna")
assert len(packed) == 263   # 13-byte wire header + 250 packed bytes
assert unpack_sequence(packed) == ("dna", "ACGT" * 250)
~~~

The wire format is `SQS1 | kind:u8 | length:u32 | CRC32(ASCII residues) |
high-order-first packed residues | zero tail padding`.

| Kind | Ordered accepted alphabet | Bits / residue |
|---|---|---:|
| DNA | ACGT | 2 |
| RNA | ACGU | 2 |
| Protein | ACDEFGHIKLMNPQRSTVWY | 5 |

Invalid, ambiguous, gap, lowercase and nonstandard symbols are
**rejected**, never replaced by a misleading default. For IUPAC ambiguous
nucleotides, nonstandard amino acids and modified residues, first choose
and version an explicitly lossless larger alphabet, rather than
silently mapping them to A/C/G/T or a 20-residue code.
There is no implicit Unicode normalization or parsing of FASTA.

Once the SSIS packer has produced bytes, **PSWB's optional** SPA1
`alphabet_encode(packed, characters)` can represent them using
arbitrary hiragana/katakana/kanji/individual emoji codepoints.
The SPA1 format is defined at
[PySaiyanWeBoo #338](https://github.com/myon-bioinformatics/PySaiyanWeBoo/pull/338);
the 13-byte SQS1 header remains inside SPA1's bytes.

At 1000 DNA bases, SQS1 is **263 bytes** instead of 1000 ASCII bytes.
For 1000 standard protein residues, it is **638 bytes** instead of 1000.
These are exact examples before adding SPA1's 20-byte envelope or its
UTF-8 character encoding. They are **not** measurements of on-disk
size, real input text with FASTA annotations, or LLM token count.

For payloads above PSWB's initial 8192-byte frame cap, chunk a
stream into separately versioned frames; do not silently truncate.
SSIS supports sequences of up to 1,000,000 accepted residues.
Only stdlib, no external fetch, CCCC, browser or plotting dependency.
Tests: `python -S -m unittest discover -s tests -p test_sequence_bitpack.py -v`.
