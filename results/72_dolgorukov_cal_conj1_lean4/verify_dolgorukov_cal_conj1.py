"""Pinned public-replay entry point. Place beside the submitted gzip archive.
Default: archive integrity, independent finite recheck and native Lean acceptance.
Use --finite-only if the pinned Lean/Lake tools are not installed; no seal then.
"""
import gzip
import hashlib
import io
import os
from pathlib import Path
from pathlib import PurePosixPath
import subprocess
import sys
import tarfile
import tempfile

ARCHIVE = 'DolgorukovCalConj1_Lean4.tar.gz'
ROOT = 'DolgorukovCalConj1_Lean4/'
EXPECTED = '1d0f8de791f512fbb65ece6b9e0131a53075a50a68121d01e68f36114a8d9c2a'
MANIFEST = 'cfbf7748ef32a9d9bf21a0cc3cf8869286e1c26179474548f3e3473db5b16ec7'
FINITE = '070a1c92beab9f9375f63f041c852acf303b9f38973c2c2afd02855510d7d82e'

def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    require(sys.version_info[:2] >= (3,9),'Python 3.9+ required')
    extra=sys.argv[1:]; require(extra in ([],['--finite-only']),'usage: verify_dolgorukov_cal_conj1.py [--finite-only]')
    raw=Path(__file__).with_name(ARCHIVE).read_bytes()
    require(hashlib.sha256(raw).hexdigest()==EXPECTED and raw[:2]==b'\x1f\x8b' and raw[4:8]==bytes(4),'archive mismatch')
    with tarfile.open(fileobj=io.BytesIO(gzip.decompress(raw)),mode='r:') as tar:
        files={}
        for ent in tar:
            require(ent.name.startswith(ROOT) and ent.isfile() and ent.mode==0o644 and
                    ent.uid==ent.gid==ent.mtime==0 and ent.uname==ent.gname=='','unclean tar entry')
            rel=ent.name[len(ROOT):]; path=PurePosixPath(rel)
            require(rel and path.as_posix()==rel and not path.is_absolute() and
                    not {'.','..','.lake','__pycache__'}.intersection(path.parts) and
                    '\\' not in rel and ':' not in rel and rel not in files,'unsafe member')
            content=tar.extractfile(ent).read()
            require(b'\r' not in content and b'\x00' not in content,'not LF text')
            files[rel]=content
    sums=files['SHA256SUMS.txt']
    require(hashlib.sha256(sums).hexdigest()==MANIFEST,'manifest anchor')
    pairs=[line.split('  ',1) for line in sums.decode('ascii').splitlines()]
    require(sorted(k for _,k in pairs)==sorted(set(files)-{'SHA256SUMS.txt'}),'manifest coverage')
    for digest,rel in pairs:
        require(hashlib.sha256(files[rel]).hexdigest()==digest,'hash: '+rel)
    require(files['lean-toolchain']==b'leanprover/lean4:v4.34.1\n' and
            hashlib.sha256(files['tools/Finite.py']).hexdigest()==FINITE,'pinned sources')
    print('Archive, paths, modes, digests and Lean pin verified.',flush=True)
    env=dict(os.environ); env.pop('ELAN_TOOLCHAIN',None)
    env.update(PYTHONUTF8='0',LEAN_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    with tempfile.TemporaryDirectory(prefix='cal_replay_') as temp:
        root=Path(temp)
        try:
            for rel,content in files.items():
                fn=root.joinpath(*PurePosixPath(rel).parts); fn.parent.mkdir(parents=True,exist_ok=True)
                fn.write_bytes(content)
            tool='tools/Finite.py' if extra else 'tools/Accept.py'
            argv=[sys.executable,'-B','-S']+(['-O'] if sys.flags.optimize else [])+[tool]
            subprocess.run(argv,cwd=root,env=env,check=True)
        finally:
            for x in root.rglob('*'):
                if x.is_file(): x.chmod(0o644)

if __name__=='__main__':
    main()
