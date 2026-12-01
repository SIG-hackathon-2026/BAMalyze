"""Reference FASTA helpers."""

import gzip
from collections.abc import Mapping

_UPPERCASE_BASES = bytes.maketrans(b"acgtn", b"ACGTN")


def fasta_gc(path: str) -> tuple[float | None, dict[str, int]]:
    """Compute the GC percentage of a (optionally gzipped) FASTA file.

    GC is computed over A/C/G/T only (N and IUPAC codes are ignored).

    Returns:
        The GC percentage (``None`` when there are no A/C/G/T bases) and the length of
        each sequence, keyed by the first word of its header.
    """
    opener = gzip.open if path.endswith(".gz") else open
    gc = at = 0
    name: str | None = None
    seq_len = 0
    lengths: dict[str, int] = {}
    with opener(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    lengths[name] = seq_len
                words = line[1:].split()
                name = words[0].decode() if words else ""
                seq_len = 0
                continue
            line = line.strip().translate(_UPPERCASE_BASES)
            seq_len += len(line)
            gc += line.count(b"G") + line.count(b"C")
            at += line.count(b"A") + line.count(b"T")
    if name is not None:
        lengths[name] = seq_len
    return (100.0 * gc / (gc + at) if gc + at else None), lengths


def compare_with_header(fasta_lengths: Mapping[str, int], contig_lengths: Mapping[str, int]) -> str | None:
    """Check that a FASTA matches the BAM header.

    Returns:
        ``None`` when names and lengths match, otherwise a (Dutch) warning message.
    """
    common = set(fasta_lengths) & set(contig_lengths)
    if not common:
        return "Geen enkele sequentienaam uit de FASTA komt voor in de BAM-header; controleer de referentie."
    if any(fasta_lengths[c] != contig_lengths[c] for c in common) or len(common) < len(contig_lengths):
        return "De FASTA wijkt af van de BAM-header (andere namen of lengtes); GC is berekend over de hele FASTA."
    return None
