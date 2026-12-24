"""Verify and replay the symbolic-power artifact. Python 3.9+, standard library."""
import argparse
import hashlib
from pathlib import Path, PurePosixPath
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile

DIGEST = "04e901a71fb87e9a7b51d0b619c4a89e2a79e8049b32ff7bc1a579ce6106ef66"
PREFIX = "NguyenSymbolicQ46_Lean4"

def check(ok, message):
    if not ok:
        raise ValueError(message)

def main():
    sys.stdout.reconfigure(encoding="utf-8",newline="\n")
    sys.stderr.reconfigure(encoding="utf-8",newline="\n")
    check(sys.version_info[:2]>=(3,9),"Python 3.9+")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",nargs="?",type=Path,default=Path(__file__).resolve().with_name(PREFIX+".tar.gz"))
    parser.add_argument("--finite-only",action="store_true",help="skip Lean gates; never validates the full project")
    args=parser.parse_args()
    check(hashlib.sha256(args.archive.read_bytes()).hexdigest()==DIGEST,"archive digest mismatch")
    tmp=Path(tempfile.mkdtemp(prefix="q46-replay-"))
    try:
        seen=set()
        with tarfile.open(args.archive,"r:gz") as tf:
            for m in tf:
                parts=PurePosixPath(m.name).parts
                check(m.isfile() and 1<len(parts) and parts[0]==PREFIX and all(x not in (".","..","") and ":" not in x and chr(92) not in x for x in parts),"unsafe member")
                check(m.name not in seen and m.size<2000000,"duplicate or oversized member")
                seen.add(m.name)
                dest=tmp.joinpath(*parts);dest.parent.mkdir(parents=True,exist_ok=True)
                with tf.extractfile(m) as r:
                    blob=r.read()
                check(len(blob)==m.size,"truncated")
                dest.write_bytes(blob)
        root=tmp/PREFIX
        env=os.environ.copy()
        env.pop("ELAN_TOOLCHAIN",None)
        env.update(PYTHONUTF8="0",LEAN_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
        if args.finite_only:
            files={}
            for l in (root/"SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
                h,p=l.split("  ",1);check(hashlib.sha256((root/p).read_bytes()).hexdigest()==h,"manifest "+p);files[p]=h
            check(len(files)+1==len(seen),"manifest coverage")
            for mode in ([],["-O"]):
                subprocess.run([sys.executable,"-B","-S"]+mode+["tools/Finite.py"],check=True,cwd=root,env=env)
            print("FINITE_ONLY_NOT_A_KERNEL_SEAL")
        else:
            subprocess.run([sys.executable,"-B","-S"]+(["-O"] if sys.flags.optimize else [])+["tools/Accept.py"],check=True,cwd=root,env=env)
    finally:
        for p in tmp.rglob("*"):
            if p.is_file():
                p.chmod(0o644)
        shutil.rmtree(tmp)
if __name__=="__main__":
    main()
