"""Standalone archive validator. Run next to LiangPartizanOctal_Lean4.tar.gz."""
import hashlib
import os
import pathlib
import subprocess
import sys
import tarfile
import tempfile
class CheckError(Exception):
    pass
def ck(condition,label):
    if not condition:
        raise CheckError(label)
def main():
    sys.stdout.reconfigure(encoding='utf-8',newline='\n')
    sys.stderr.reconfigure(encoding='utf-8',newline='\n')
    ck(sys.version_info[:2] >= (3, 9),'Python 3.9 or later required')
    package=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else pathlib.Path(__file__).with_name('LiangPartizanOctal_Lean4.tar.gz')
    ck(hashlib.sha256(package.read_bytes()).hexdigest()=='e44b66ce2859ff643eaf1b54d52060065090caf5d0fa18ebdda4fb3daef72439','archive digest')
    with tempfile.TemporaryDirectory() as d:
        root=pathlib.Path(d)
        with tarfile.open(package,'r:gz') as tf:
            names=set()
            for m in tf.getmembers():
                parts=pathlib.PurePosixPath(m.name).parts
                ck(parts and m.name=='/'.join(parts) and not m.name.startswith('/') and '..' not in parts and '\\' not in m.name and ':' not in m.name,'path')
                ck(m.name not in names and m.isfile() and m.size<10_000_000,'member')
                names.add(m.name)
                f=root.joinpath(*parts)
                f.parent.mkdir(parents=True,exist_ok=True)
                f.write_bytes(tf.extractfile(m).read())
        # The extracted root contains the archive's pinned lean-toolchain before either child starts.
        ck((root/'lean-toolchain').read_text(encoding='utf-8').strip()=='leanprover/lean4:v4.34.1','pin')
        env=os.environ.copy()
        env.pop('ELAN_TOOLCHAIN',None)
        env.update(PYTHONUTF8='0',LEAN_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
        prev=None
        for flags in ([],['-O']):
            p=subprocess.run([sys.executable,'-B','-S']+flags+['tools/Accept.py'],cwd=root,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            ck(p.returncode==0 and p.stderr==b'',p.stderr.decode('utf-8',errors='replace')[-1600:])
            cur=p.stdout.replace(b'\r\n',b'\n')
            ck(cur.endswith(b'LIANG_PARTIZAN_OCTAL_VERIFIED\n'),'scope sentinel')
            ck(prev is None or prev==cur,'nondeterministic output')
            prev=cur
        print(prev.decode('utf-8'),end='')
        print('stdout_sha256='+hashlib.sha256(prev).hexdigest())
        for f in root.rglob('*'):
            if f.is_file():
                f.chmod(0o644)
if __name__=='__main__':
    main()
