#!/usr/bin/env python3
"""Emit a dmr_metadata.csv skeleton listing every sample the Snakefile detects.

The condition column is left blank on purpose; fill it in with the group labels
used by `dmr.group_a` / `dmr.group_b` in config.yaml.

Usage:
    src/make_dmr_metadata.py [fastq_dir] > dmr_metadata.csv
"""

import glob
import os
import re
import sys


def detect_samples(fastq_dir):
    samples = set()
    r1_files = glob.glob(os.path.join(fastq_dir, "**", "*READ1*.fastq.gz"), recursive=True)
    for path in r1_files:
        basename = os.path.basename(path)
        if "Undetermined" in basename:
            continue
        if "-READ1" in basename:
            name = basename.split("-READ1", 1)[0]
        elif "_R1_" in basename:
            name = basename.split("_R1_", 1)[0]
        else:
            name = re.sub(r"(.*)(_R?1).*", r"\1", basename)
        name = name.rstrip("-_.")
        if name and name != "Undetermined":
            samples.add(name)
    return sorted(samples)


def main():
    fastq_dir = sys.argv[1] if len(sys.argv) > 1 else "data/FASTQ"
    samples = detect_samples(fastq_dir)
    if not samples:
        sys.exit(f"No samples detected in '{fastq_dir}'")
    print("sample,condition")
    for sample in samples:
        print(f"{sample},")


if __name__ == "__main__":
    main()
