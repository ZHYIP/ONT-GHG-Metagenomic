#!/usr/bin/env python3
"""timed.py <out.tsv> <command ...>: run the command; write its wall-clock seconds and peak memory (GB)."""
import resource
import subprocess
import sys
import time

t = time.time()
subprocess.run(sys.argv[2:], check=True)
with open(sys.argv[1], "w") as o:
    o.write(f"seconds\tpeak_GB\n{time.time() - t:.0f}\t{resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1048576:.2f}\n")
