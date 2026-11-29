#!/usr/bin/env python3
"""Join user-selected AB1 paths to explicit sample/locus metadata."""
import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("metadata", type=Path, help="TSV with source_file and trace identifiers")
    parser.add_argument("output", type=Path, help="new inventory TSV")
    args = parser.parse_args()
    fields = ("source_file", "filename", "candidate_subject_id", "group", "locus")
    records, filenames, stems, groups = [], set(), set(), {}
    try:
        with args.metadata.open(newline="", encoding="utf-8") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            if not reader.fieldnames or not set(fields).issubset(reader.fieldnames):
                raise ValueError("missing metadata columns: " + ", ".join(fields))
            if len(set(reader.fieldnames)) != len(reader.fieldnames) or "extension" in reader.fieldnames:
                raise ValueError("duplicate column or reserved column 'extension'")
            columns = [*reader.fieldnames, "extension"]
            for line, row in enumerate(reader, 2):
                if None in row or any(not row[field] or row[field] == "NA" for field in fields):
                    raise ValueError(f"invalid or missing metadata at line {line}")
                path = args.metadata.resolve().parent / row["source_file"]
                name = row["filename"]
                if path.suffix.lower() != ".ab1" or not path.is_file() or name != path.name:
                    raise ValueError(f"source_file must be an existing AB1 matching filename, line {line}")
                if not name.endswith(".ab1") or any(c.isspace() or c == "|" for c in name):
                    raise ValueError(f"filename requires a lowercase .ab1 suffix and no whitespace or pipe, line {line}")
                if any(c.isspace() or c == "|" for c in row["group"]):
                    raise ValueError(f"group cannot contain whitespace or pipe, line {line}")
                if name in filenames or path.stem.casefold() in stems:
                    raise ValueError(f"duplicate AB1 filename, line {line}")
                if row["locus"] not in {"DLOOP", "MTCYB"}:
                    raise ValueError(f"unsupported locus, line {line}")
                if groups.setdefault(row["candidate_subject_id"], row["group"]) != row["group"]:
                    raise ValueError(f"conflicting subject groups, line {line}")
                filenames.add(name)
                stems.add(path.stem.casefold())
                row["source_file"], row["extension"] = str(path.resolve()), "ab1"
                records.append(row)
        if not records:
            raise ValueError("metadata must include at least one AB1")
        with args.output.open("x", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, columns, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
    except (OSError, ValueError) as error:
        parser.exit(2, f"AB1 inventory error: {error}\n")


if __name__ == "__main__":
    main()
