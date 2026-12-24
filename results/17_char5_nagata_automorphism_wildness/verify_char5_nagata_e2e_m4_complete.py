"""Authenticates and verifies the Char-5 Nagata End-to-End M4 Complete archive and optionally replays the full kernel and mutation suite."""
import argparse
import ast
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import tarfile
import tempfile

NAME = 'Char5NagataEndToEnd_Lean4_M4_Complete.tar.gz'
DIGEST = '6669c5f02333854d9ef135b54ed9acc25ad80afb96410a34453ae5d6fbb15d5a'
SIZE = 188077
TOP = 'Char5NagataEndToEnd_Lean4_M4'

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def digest(data):
    return hashlib.sha256(data).hexdigest()

def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    check(sys.version_info >= (3, 9), 'Python 3.9+ required')
    parser = argparse.ArgumentParser()
    parser.add_argument('--archive', type=Path, default=Path(__file__).resolve().with_name(NAME))
    parser.add_argument('--kernel', action='store_true')
    parser.add_argument('--timings', type=Path)
    args = parser.parse_args()
    check(args.archive.stat().st_size == SIZE, 'archive size mismatch')
    blob = args.archive.read_bytes()
    check(digest(blob) == DIGEST, 'archive SHA-256 mismatch')
    files = {}
    with tarfile.open(fileobj=io.BytesIO(blob), mode='r:gz') as t:
        for item in t:
            p = PurePosixPath(item.name)
            check(item.isfile() and p.as_posix() == item.name and p.parts[0] == TOP and len(p.parts)>1 and all(re.fullmatch('[A-Za-z0-9._-]+',c) and c not in ('.','..') for c in p.parts), 'unexpected archive entry')
            k = '/'.join(p.parts[1:])
            check(k not in files and 0<=item.size<=4194304 and not set(p.parts).intersection({'.lake','__pycache__'}) and not k.endswith(('.olean','.pyc')), 'duplicate or cache artifact')
            files[k] = t.extractfile(item).read()
    rows = files['SHA256SUMS.txt'].decode('utf-8').splitlines()
    expected = {}
    for row in rows:
        h,k = row.split('  ',1)
        check(k not in expected, 'duplicate manifest row')
        expected[k] = h
    check(expected == {k:digest(v) for k,v in files.items() if k!='SHA256SUMS.txt'},'manifest invalid')
    mods = [k for k in files if k.endswith('.lean') and not k.startswith('tools/')]
    check(len(mods)==72 and all(files[k].startswith(b'module\n') for k in mods),'module inventory')
    check(json.loads(files['lake-manifest.json'])['packages']==[],'dependency inventory')
    check(files['lean-toolchain'].rstrip()==b'leanprover/lean4:v4.34.1','toolchain')
    source = files['Core/KurodaBlackbox.lean'].decode('utf-8')
    fields = re.findall(r'^  (h_[a-z0-9_]+)\s*:',source,re.M)
    check(fields == ['h_s5_ternary','h_s6_inductive','h_s7_weak_su'],'field names')
    tests = json.loads(files['tools/mutations.json'])
    check(len(tests)>=95 and len({r[3] for r in tests})==len(tests),'mutation list')
    for k in ('tools/Accept.py',):
        tree=ast.parse(files[k])
        check(not any(isinstance(i,(ast.Assert,ast.Div)) or isinstance(i,ast.Constant) and isinstance(i.value,float) for i in ast.walk(tree)),'nonportable Python')
    print('M4_ARCHIVE_SHA256='+DIGEST)
    print('MANIFEST='+str(len(rows))+' MODULES=72 BLACKBOX_FIELDS=3 MUTATIONS='+str(len(tests)))
    if args.kernel:
        with tempfile.TemporaryDirectory() as td:
            root=Path(td).joinpath(TOP);root.mkdir()
            for k,v in files.items():
                fp=root.joinpath(*PurePosixPath(k).parts);fp.parent.mkdir(parents=True,exist_ok=True);fp.write_bytes(v)
            cmd=[sys.executable,'-B','-S']+([] if __debug__ else ['-O'])+[str(root.joinpath('tools','Accept.py'))]
            if args.timings:
                cmd+=['--timings',str(args.timings.resolve())]
            proc=subprocess.run(cmd,cwd=str(root),stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            sys.stdout.flush()
            sys.stdout.buffer.write(proc.stdout);sys.stdout.buffer.flush()
            sys.stderr.buffer.write(proc.stderr);sys.stderr.buffer.flush()
            check(proc.returncode==0,'kernel gate failed')
    print('M4_KERNEL_VERIFIED' if args.kernel else 'M4_FAST_INVENTORY_VERIFIED_NOT_A_KERNEL_REPLAY')
    return 0

if __name__ == '__main__':
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError, tarfile.TarError, subprocess.SubprocessError) as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)
