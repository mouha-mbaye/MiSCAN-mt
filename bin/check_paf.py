#!/usr/bin/env python3
"""Check archived PAF syntax and match query keys and lengths to trimmed metrics."""
import argparse
import csv
import re
from pathlib import Path

CIGAR = re.compile(r"(?:[1-9][0-9]*[MIDNSHP=X])+")
UNSIGNED = re.compile(r"[0-9]+")


def read_lengths(path):
    lengths = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name = row["filename"]
            if not name.endswith(".ab1") or name[:-4] in lengths:
                raise ValueError("metrics require unique filenames ending in .ab1")
            length = row["trimmed_length"]
            lengths[name[:-4]] = None if length in ("", "NA") else int(length)
    if not lengths:
        raise ValueError("metrics contain no reads")
    return lengths


def validate(path, lengths, mitochondrial):
    count = 0
    with path.open(encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            fields = line.rstrip("\r\n").split("\t")
            location = f"{path}, line {number}"
            if len(fields) < 12 or any(not UNSIGNED.fullmatch(fields[i])
                                       for i in (1, 2, 3, 6, 7, 8, 9, 10, 11)):
                raise ValueError(f"invalid PAF fields in {location}")
            query, target = fields[0].split("|", 1)[0], fields[5]
            qlen, start, end = map(int, fields[1:4])
            tlen, left, right, matches, block, mapq = map(int, fields[6:12])
            if query not in lengths or lengths[query] != qlen:
                raise ValueError(f"query absent from metrics or incompatible length in {location}")
            if (fields[4] not in ("+", "-") or not (0 <= start < end <= qlen)
                    or not (0 <= left < right <= tlen) or not (0 <= matches <= block and block > 0)
                    or not 0 <= mapq <= 255 or not target
                    or (mitochondrial and (target != "NC_012920.1" or tlen != 16569))):
                raise ValueError(f"invalid PAF alignment interval, target or count in {location}")
            cigars = [tag[5:] for tag in fields[12:] if tag.startswith("cg:Z:")]
            if len(cigars) != 1 or not CIGAR.fullmatch(cigars[0]):
                raise ValueError(f"missing or malformed CIGAR in {location}")
            count += 1
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("metrics", type=Path)
    parser.add_argument("mitochondrial_paf", type=Path)
    parser.add_argument("nuclear_paf", type=Path)
    parser.add_argument("--confirmed-empty", action="append", choices=("mt", "nuclear"), default=[],
                        help="permit an empty PAF only after checking its alignment completed successfully")
    args = parser.parse_args()
    try:
        lengths = read_lengths(args.metrics)
        for name, path in (("mt", args.mitochondrial_paf), ("nuclear", args.nuclear_paf)):
            count = validate(path, lengths, name == "mt")
            if not count and name not in args.confirmed_empty:
                raise ValueError(f"empty {name} PAF: verify successful alignment before using --confirmed-empty {name}")
            print(f"{name}: {count} PAF records checked")
    except (OSError, KeyError, ValueError) as error:
        parser.exit(2, f"PAF validation error: {error}\n")


if __name__ == "__main__":
    main()
