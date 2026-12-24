"""Join tables that have the same header line into one.

Usage:
    python -I join_tables.py OUT.tsv IN.tsv [IN.tsv ...]
"""
import sys
from pathlib import Path


def main():
    out, parts = sys.argv[1], sys.argv[2:]
    header = None
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="\n", encoding="utf-8") as dst:
        for path in parts:
            with open(path, encoding="utf-8") as fh:
                lines = fh.read().splitlines()
            if header is None:
                header = lines[0]
                dst.write(header + "\n")
            elif lines[0] != header:
                sys.exit(f"{path}: different header")
            dst.write("".join(line + "\n" for line in lines[1:]))


if __name__ == "__main__":
    main()
