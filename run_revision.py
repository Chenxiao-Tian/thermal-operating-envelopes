#!/usr/bin/env python3
"""Regenerate the revised experiments and figures with explicit thread settings.

Archived legacy references are reused unless absent or --rebuild-legacy is set.
Every child process receives one-thread BLAS/OpenMP environment variables before
NumPy/SciPy are imported. This driver does not compile the LaTeX manuscript.
"""
from __future__ import annotations
import argparse
from datetime import datetime,timezone
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent
LEGACY_REFERENCES=[ROOT/'data'/f'reference_c{c}.json' for c in (1,10,100)]
THREAD_SETTINGS={'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
REVISION_STAGES=[
    'revision_engineering.py',
    'revision_enrichment.py',
    'revision_enrichment_independent_audit.py',
    'revision_twofield.py',
    'make_revision_figures.py',
]

def utc_now():
    return datetime.now(timezone.utc).isoformat()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild-legacy',action='store_true',
                        help='Recompute the legacy datasets before the revision even when their reference files are present.')
    args=parser.parse_args()
    missing=[str(p.relative_to(ROOT)) for p in LEGACY_REFERENCES if not p.is_file()]
    rebuild=args.rebuild_legacy or bool(missing)
    stages=(['run_all.py'] if rebuild else [])+REVISION_STAGES
    absent_scripts=[name for name in stages if not (ROOT/name).is_file()]
    if absent_scripts:
        raise SystemExit('Missing required script(s): '+', '.join(absent_scripts))
    child_env=os.environ.copy()
    child_env.update(THREAD_SETTINGS)
    data=ROOT/'data';data.mkdir(exist_ok=True)
    (ROOT/'figures').mkdir(exist_ok=True)
    receipt_path=data/'revision_run_receipt.json'
    receipt={
        'schema_version':1,'started_utc':utc_now(),'python_executable':sys.executable,
        'thread_environment_for_children':THREAD_SETTINGS,
        'legacy_action':'recomputed' if rebuild else 'reused archived references',
        'initially_missing_legacy_references':missing,'requested_rebuild_legacy':args.rebuild_legacy,
        'stages':[],'status':'running',
        'note':'This receipt describes this reproduction. It does not retroactively change the thread settings or timings of archived runs.',
    }
    start=time.perf_counter()
    receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
    if rebuild:
        print('Recomputing legacy datasets before the revised experiments.',flush=True)
    else:
        print('Reusing the included legacy reference responses.',flush=True)
    print('Child BLAS/OpenMP thread settings: '+', '.join(f'{k}={v}' for k,v in THREAD_SETTINGS.items()),flush=True)
    for name in stages:
        print(f'Running {name}',flush=True)
        tic=time.perf_counter()
        entry={'script':name,'started_utc':utc_now()}
        try:
            subprocess.run([sys.executable,str(ROOT/name)],cwd=ROOT,env=child_env,check=True)
        except subprocess.CalledProcessError as exc:
            entry.update(status='failed',returncode=exc.returncode,elapsed_seconds=time.perf_counter()-tic)
            receipt['stages'].append(entry)
            receipt.update(status='failed',finished_utc=utc_now(),elapsed_seconds=time.perf_counter()-start)
            receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
            raise SystemExit(exc.returncode)
        entry.update(status='completed',returncode=0,elapsed_seconds=time.perf_counter()-tic)
        receipt['stages'].append(entry)
        receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
        if name=='run_all.py':
            still_missing=[str(p.relative_to(ROOT)) for p in LEGACY_REFERENCES if not p.is_file()]
            if still_missing:
                receipt.update(status='failed',finished_utc=utc_now(),elapsed_seconds=time.perf_counter()-start,
                               error='Legacy run did not produce required reference files: '+', '.join(still_missing))
                receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
                raise SystemExit(receipt['error'])
    receipt.update(status='completed',finished_utc=utc_now(),elapsed_seconds=time.perf_counter()-start)
    receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
    print(f'Revised experiments, audits, numerical tables and figures completed in {receipt["elapsed_seconds"]:.1f} seconds.',flush=True)
    print('Compile manuscript/Thermal_Operating_Envelopes_Revised.tex from its manuscript directory to regenerate the paper PDF.',flush=True)

if __name__=='__main__':
    main()
