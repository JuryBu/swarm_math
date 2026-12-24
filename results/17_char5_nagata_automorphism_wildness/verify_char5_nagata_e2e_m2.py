#!/usr/bin/env python3
"""Offline, Python 3.9+ M2 verifier. Place beside the frozen archive."""
import argparse, hashlib, json, os, shutil, subprocess, sys, tarfile, tempfile
from pathlib import Path, PurePosixPath
NAME = "Char5NagataEndToEnd_Lean4_M2"
ARCHIVE = NAME + ".tar.gz"
EXPECTED = "18dc65f845c5d723d954f1df60d18d8717f6d3f941746f940d74a0388d9c7203"
def need(ok, reason):
    if not ok: raise ValueError(reason)
def sha(b): return hashlib.sha256(b).hexdigest()
def main():
    for port in (sys.stdout, sys.stderr):
        if hasattr(port, "reconfigure"): port.reconfigure(encoding="utf-8", newline="\n")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive",type=Path,nargs="?",default=Path(__file__).resolve().parent/ARCHIVE)
    ap.add_argument("--kernel",action="store_true",help="twice run the whole fresh kernel acceptance")
    ap.add_argument("--evidence-dir",type=Path,help="write logs and both host timing measurements outside the tree")
    args=ap.parse_args(); digest=sha(args.archive.read_bytes())
    need(digest==EXPECTED,"outer archive SHA256 mismatch")
    with tempfile.TemporaryDirectory() as d:
        root=Path(d); seen=set(); total=0
        with tarfile.open(str(args.archive),"r:gz") as t:
            for member in t:
                path=PurePosixPath(member.name); parts=path.parts
                need(parts and parts[0]==NAME and not path.is_absolute() and ".." not in parts and "\\" not in member.name and ":" not in member.name and member.name not in seen,"unsafe or duplicate archive member")
                seen.add(member.name); target=root.joinpath(*parts)
                if member.isdir(): target.mkdir(parents=True,exist_ok=True); continue
                need(member.isfile() and member.size<=8_000_000,"non-ordinary archive member")
                total+=member.size; need(total<=60_000_000,"oversized archive")
                target.parent.mkdir(parents=True,exist_ok=True)
                with target.open("xb") as f: shutil.copyfileobj(t.extractfile(member),f)
        pkg=root/NAME; manifest={}
        for line in (pkg/"SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
            h,n=line.split("  ",1); need(n not in manifest,"manifest repeats file"); manifest[n]=h
        got={f.relative_to(pkg).as_posix():sha(f.read_bytes()) for f in pkg.rglob("*") if f.is_file() and f.name!="SHA256SUMS.txt"}
        need(got==manifest,"inner manifest differs")
        need(json.loads((pkg/"lake-manifest.json").read_text(encoding="utf-8"))["packages"]==[],"not pure Init")
        print("ARCHIVE="+digest+" MEMBERS="+str(len(got))+" ALL_HASHES_OK")
        if args.kernel:
            logs=[]
            for mode in ([],["-O"]):
                tag="optimized" if mode else "normal"
                cmd=[sys.executable]+mode+["-B","-S",str(pkg/"tools/Accept.py"),"--timings",str(root/(tag+".json"))]
                env=dict(os.environ,LEAN_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1",PYTHONUTF8="1")
                process=subprocess.run(cmd,cwd=str(pkg),env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=3000)
                if args.evidence_dir:
                    args.evidence_dir.mkdir(parents=True,exist_ok=True)
                    (args.evidence_dir/(tag+".log")).write_bytes(process.stdout)
                    (args.evidence_dir/(tag+".stderr")).write_bytes(process.stderr)
                    if (root/(tag+".json")).exists(): shutil.copyfile(root/(tag+".json"),args.evidence_dir/(tag+".json"))
                need(process.returncode==0,tag+" kernel check failed:\n"+(process.stdout[-3000:]+process.stderr[-4000:]).decode("utf-8","replace"))
                need(not process.stderr,tag+" emitted stderr")
                timing=json.loads((root/(tag+".json")).read_text(encoding="utf-8"))
                need(timing["under_180000"] and timing["single_thread"]==1,"cold build limit")
                logs.append(process.stdout)
            need(logs[0]==logs[1],"normal/-O reports are not byte-identical")
            need(b"BLACKBOX_FIELDS=5\n" in logs[0] and b"Trust scope: Milestone 2 of 7" in logs[0],"missing M2 output")
            sys.stdout.write(logs[0].decode("utf-8"))
            print("KERNEL_DUAL_MODE_IDENTICAL_SHA256="+sha(logs[0]))
    return 0
if __name__=="__main__":
    try: sys.exit(main())
    except (ValueError,OSError,subprocess.SubprocessError,tarfile.TarError) as exc:
        print(str(exc),file=sys.stderr); sys.exit(1)
