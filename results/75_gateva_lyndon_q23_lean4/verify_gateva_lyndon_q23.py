"""Verify a pinned archive and replay from a temporary private copy."""
from pathlib import Path, PurePosixPath
import argparse
import hashlib
import os
import subprocess
import sys
import tarfile
import tempfile
DIGEST='618ee101924a2db4fddc4a79d297bdeaaa0c1def9efe44174e23f617b715a0d3'
NAME='GatevaLyndonQ23_Lean4'
def main():
    sys.stdout.reconfigure(encoding='utf-8',newline='\n')
    sys.stderr.reconfigure(encoding='utf-8',newline='\n')
    p=argparse.ArgumentParser()
    p.add_argument('--finite-only',action='store_true')
    p.add_argument('--archive',type=Path,default=Path(__file__).resolve().with_name(NAME+'-final-v2.tar.gz'))
    p.add_argument('--parallel',action='store_true',help='Run the two independent fresh acceptance directories concurrently.')
    p.add_argument('--single',action='store_true',help='Run one full replay rather than both optimization modes.')
    a=p.parse_args()
    if hashlib.sha256(a.archive.read_bytes()).hexdigest()!=DIGEST:
        raise ValueError('archive digest mismatch')
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        with tarfile.open(a.archive,'r:gz') as t:
            seen=set()
            for m in t:
                dest=PurePosixPath(m.name)
                if not m.isfile() or not dest.parts or dest.parts[0]!=NAME or '..' in dest.parts or dest.is_absolute() or '\\' in m.name or ':' in m.name or dest in seen:
                    raise ValueError('unsafe or duplicate member')
                seen.add(dest)
                f=root.joinpath(*dest.parts);f.parent.mkdir(parents=True,exist_ok=True)
                f.write_bytes(t.extractfile(m).read())
        modes=[[]] if a.single else [[],['-O']]
        def execute(mode):
            args=[sys.executable,'-B','-S']+mode+['tools/Accept.py']+(['--finite-only'] if a.finite_only else [])
            r=subprocess.run(args,cwd=root/NAME,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if r.returncode:
                sys.stdout.buffer.write(r.stdout);raise SystemExit(r.returncode)
            return r.stdout.replace(b'\r\n',b'\n')
        if a.parallel and len(modes)==2:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=2) as pool:
                outputs=list(pool.map(execute,modes))
        else:
            outputs=[execute(mode) for mode in modes]
        if len(set(outputs))!=1:raise ValueError('replay outputs differ')
        print('ARCHIVE_SHA256',DIGEST,flush=True)
        print('MODES_MATCH' if not a.single else 'SINGLE_REPLAY',flush=True)
        sys.stdout.buffer.write(outputs[0]);sys.stdout.flush()
if __name__=='__main__':main()
