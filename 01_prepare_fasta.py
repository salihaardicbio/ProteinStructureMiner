#!/usr/bin/env python3
"""
Clean a protein FASTA for ColabFold.

- Shortens headers to safe IDs (ColabFold uses the header as the output file prefix).
  MycoCosm headers like  >jgi|Lolmi1|123456|model_name  become  Lolmi1_123456
- Removes terminal stop codons ('*') and internal whitespace.
- Reports (and by default skips) sequences with non-standard residues.
- Optional length filter.
- Writes a cleaned FASTA plus an ID mapping table (new_id -> original header).

Usage:
    python3 01_prepare_fasta.py input.fasta cleaned.fasta [--min-len 30] [--max-len 1500] [--keep-nonstandard]
"""

import argparse
import re
import sys

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_fasta(path):
    header, chunks = None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:], []
            else:
                chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def make_safe_id(header):
    parts = header.split("|")
    if parts[0] == "jgi" and len(parts) >= 3:
        raw_id = f"{parts[1]}_{parts[2]}"
    else:
        raw_id = header.split()[0]
    return re.sub(r"[^A-Za-z0-9_.-]", "_", raw_id)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input_fasta")
    parser.add_argument("output_fasta")
    parser.add_argument("--min-len", type=int, default=30)
    parser.add_argument("--max-len", type=int, default=1500)
    parser.add_argument("--keep-nonstandard", action="store_true",
                        help="Keep sequences containing X/B/Z/U/O etc. (default: skip them)")
    args = parser.parse_args()

    mapping_path = args.output_fasta.rsplit(".", 1)[0] + "_id_map.tsv"
    seen_ids = {}
    counts = {"total": 0, "written": 0, "too_short": 0, "too_long": 0, "nonstandard": 0}

    with open(args.output_fasta, "w") as out_fasta, open(mapping_path, "w") as out_map:
        out_map.write("new_id\toriginal_header\tlength\n")
        for header, seq in read_fasta(args.input_fasta):
            counts["total"] += 1
            seq = seq.replace(" ", "").upper().rstrip("*")

            if len(seq) < args.min_len:
                counts["too_short"] += 1
                continue
            if len(seq) > args.max_len:
                counts["too_long"] += 1
                continue

            bad = set(seq) - STANDARD_AA
            if bad and not args.keep_nonstandard:
                counts["nonstandard"] += 1
                print(f"Skipped (non-standard residues {''.join(sorted(bad))}): {header}", file=sys.stderr)
                continue

            safe_id = make_safe_id(header)
            if safe_id in seen_ids:
                seen_ids[safe_id] += 1
                safe_id = f"{safe_id}_{seen_ids[safe_id]}"
            else:
                seen_ids[safe_id] = 0

            out_fasta.write(f">{safe_id}\n{seq}\n")
            out_map.write(f"{safe_id}\t{header}\t{len(seq)}\n")
            counts["written"] += 1

    print(f"Input sequences:       {counts['total']}")
    print(f"Written:               {counts['written']}")
    print(f"Skipped, too short:    {counts['too_short']} (< {args.min_len} aa)")
    print(f"Skipped, too long:     {counts['too_long']} (> {args.max_len} aa)")
    print(f"Skipped, non-standard: {counts['nonstandard']}")
    print(f"Cleaned FASTA:         {args.output_fasta}")
    print(f"ID mapping table:      {mapping_path}")


if __name__ == "__main__":
    main()
