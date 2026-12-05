#!/usr/bin/env python3
"""Recompute all published numerical data, without requiring network access."""
from pathlib import Path
import subprocess,sys,time
P=Path(__file__).resolve().parent
start=time.perf_counter()
for filename in ['fem_envelope.py','supplementary.py','independent_checks.py','export_metrics.py']:
    print(f'Running {filename}',flush=True)
    subprocess.run([sys.executable,str(P/filename)],cwd=P,check=True)
print(f'All numerical datasets regenerated in {time.perf_counter()-start:.1f} s.',flush=True)
