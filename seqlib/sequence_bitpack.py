"""Lossless, explicit 2-bit DNA/RNA and 5-bit protein sequence packing.

Not a character-encoding, encryption or structure predictor. This is a
domain-specific pre-processing step for generic byte-to-text codecs (PSWB).
No third-party dependencies, implicit alphabet inference or fuzzy remapping.
"""
import zlib

MAGIC = b"SQS1"
HEADER = 13
MAX_RESIDUES = 1_000_000
_ALPHABETS = {"dna": ("ACGT", 2, 1), "rna": ("ACGU", 2, 2),
              "protein": ("ACDEFGHIKLMNPQRSTVWY", 5, 3)}
__all__ = ["pack_sequence", "unpack_sequence"]


def pack_sequence(sequence: str, kind: str) -> bytes:
    """Pack a plain uppercase sequence; reject ambiguity/lowercase/gaps.

    Wire format: SQS1 | kind uint8 | length uint32 | CRC32(sequence ASCII)
                 | residues packed high bit first, with zero tail padding.
    """
    if kind not in _ALPHABETS:
        raise ValueError("kind must be dna, rna or protein")
    if not isinstance(sequence, str):
        raise TypeError("sequence must be text")
    if len(sequence) > MAX_RESIDUES:
        raise ValueError("sequence exceeds 1,000,000 residues")
    alphabet, width, kind_id = _ALPHABETS[kind]
    indices = {symbol: i for i, symbol in enumerate(alphabet)}
    bits = 0
    for position, symbol in enumerate(sequence):
        if symbol not in indices:
            raise ValueError(f"unsupported {kind} residue at offset {position}: {symbol!r}")
        bits = (bits << width) | indices[symbol]
    total_bits = len(sequence) * width
    padding = (-total_bits) % 8
    payload = (bits << padding).to_bytes((total_bits + 7) // 8, "big")
    return (MAGIC + bytes([kind_id]) + len(sequence).to_bytes(4, "big") +
            zlib.crc32(sequence.encode("ascii")).to_bytes(4, "big") + payload)


def unpack_sequence(data: bytes, *, expected_kind: str | None = None) -> tuple[str, str]:
    """Restore (kind, exact uppercase sequence). Inconsistent padding fails."""
    if type(data) is not bytes or len(data) < HEADER:
        raise ValueError("invalid packed sequence")
    if data[:4] != MAGIC:
        raise ValueError("unexpected sequence packing version")
    lookup = {config[2]: (name, config[0], config[1])
              for name, config in _ALPHABETS.items()}
    if data[4] not in lookup:
        raise ValueError("unknown molecule alphabet ID")
    kind, alphabet, width = lookup[data[4]]
    if expected_kind is not None and expected_kind != kind:
        raise ValueError("molecule alphabet mismatch")
    residues = int.from_bytes(data[5:9], "big")
    if residues > MAX_RESIDUES:
        raise ValueError("residue count exceeds limit")
    total_bits = residues * width
    byte_count = (total_bits + 7) // 8
    if len(data) != HEADER + byte_count:
        raise ValueError("packed length is inconsistent")
    padding = (-total_bits) % 8
    packed = int.from_bytes(data[HEADER:], "big")
    if packed & ((1 << padding) - 1):
        raise ValueError("nonzero tail padding")
    packed >>= padding
    symbols = []
    mask = (1 << width) - 1
    for _ in range(residues):
        index = packed & mask
        if index >= len(alphabet):
            raise ValueError("unused protein residue code")
        symbols.append(alphabet[index])
        packed >>= width
    if packed:
        raise ValueError("unexpected nonzero sequence prefix")
    sequence = "".join(reversed(symbols))
    if zlib.crc32(sequence.encode("ascii")) != int.from_bytes(data[9:13], "big"):
        raise ValueError("sequence CRC32 mismatch")
    return kind, sequence
