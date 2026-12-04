# This script assumes that the reference is found in the 1st line of the alignment
import sys
from Bio import SeqIO

GAP_CHARS = {"-", "_"}
STOP_CODONS = {"taa", "tag", "tga"}


def is_gap(base):
    return base in GAP_CHARS


def count_frameshifts_vs_reference(ref, qry):
    """
    Count frameshift events relative to the reference.

    A gap in either sequence represents an insertion/deletion event.
    Columns where BOTH sequences have a gap are ignored.
    Consecutive gaps of the same type form one event.
    Events whose lengths are not multiples of three count as frameshifts.

    Leading and trailing gaps in the query are ignored.
    """
    ref = str(ref).lower()
    qry = str(qry).lower()

    # Find the first and last non-gap positions in the query
    try:
        first = next(i for i, q in enumerate(qry) if not is_gap(q))
        last = len(qry) - 1 - next(
            i for i, q in enumerate(reversed(qry)) if not is_gap(q)
        )
    except StopIteration:
        return 0

    frameshifts = 0
    gap_len = 0
    gap_type = None

    def close_gap(length):
        return int(length > 0 and length % 3 != 0)

    for r, q in zip(ref[first:last + 1], qry[first:last + 1]):

        # Ignore columns where both sequences have a gap
        if is_gap(r) and is_gap(q):
            continue

        # Identify insertions and deletions
        if is_gap(r) and not is_gap(q):
            current_type = "insertion"
        elif is_gap(q) and not is_gap(r):
            current_type = "deletion"
        else:
            current_type = None

        if current_type is not None:
            if current_type == gap_type:
                gap_len += 1
            else:
                frameshifts += close_gap(gap_len)
                gap_len = 1
                gap_type = current_type
        else:
            frameshifts += close_gap(gap_len)
            gap_len = 0
            gap_type = None

    frameshifts += close_gap(gap_len)

    return frameshifts


def count_inframe_stops_vs_reference(ref, qry):
    """
    Count stop codons in the query after removing alignment gaps.

    Codons are formed from consecutive query bases, ignoring both
    '-' and '_' characters. Codons containing N are ignored.
    """
    qry = str(qry).lower()

    # Remove alignment gaps before forming codons
    ungapped_qry = "".join(base for base in qry if not is_gap(base))

    stops = 0

    for i in range(0, len(ungapped_qry) - 2, 3):
        codon = ungapped_qry[i:i + 3]

        if "n" not in codon and codon in STOP_CODONS:
            stops += 1

    return stops


def analyze_alignment(fasta_file):
    records = list(SeqIO.parse(fasta_file, "fasta"))

    if not records:
        raise ValueError("The FASTA file contains no sequences.")

    ref = records[0]

    print("Sequence_ID\tFrameshifts_vs_Ref\tIn-frame_Stop_Codons")

    for record in records[1:]:
        fs = count_frameshifts_vs_reference(ref.seq, record.seq)
        stops = count_inframe_stops_vs_reference(ref.seq, record.seq)

        print(f"{record.id}\t{fs}\t{stops}")


def analyze_alignment(fasta_file):
    records = list(SeqIO.parse(fasta_file, "fasta"))
    ref = records[0]

    print("Sequence_ID\tFrameshifts_vs_Ref\tIn-frame_Stop_Codons")

    for record in records[1:]:
        fs = count_frameshifts_vs_reference(ref.seq, record.seq)
        stops = count_inframe_stops_vs_reference(ref.seq, record.seq)

        print(f"{record.id}\t{fs}\t{stops}")


# ---- run ----

infile = sys.argv[1]

analyze_alignment(infile)
