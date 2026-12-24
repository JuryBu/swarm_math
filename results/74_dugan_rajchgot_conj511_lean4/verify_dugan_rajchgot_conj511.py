"""Verify the pinned Dugan--Park--Selover Conjecture 5.11 proof archive."""
import argparse
import hashlib
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import tarfile
import tempfile

ARCHIVE = "DuganRajchgotConj511_Lean4.tar.gz"
SHA = "47b8740a9ce34de45fb04adea9046c4ac435dc848ad5113343d995ce86a112ea"
TOP = "DuganRajchgotConj511"
FULL = "DUGAN_RAJCHGOT_CONJ511_VERIFIED"

def need(test, message):
    if not test:
        raise RuntimeError(message)

def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    need(sys.version_info[:2] >= (3, 9), "CPython 3.9 or later is required")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--finite-only", action="store_true", help="run independent finite checks only; not a proof")
    ap.add_argument("--archive", type=Path, default=Path(__file__).resolve().with_name(ARCHIVE))
    args = ap.parse_args()
    digest = hashlib.sha256(args.archive.read_bytes()).hexdigest()
    need(digest == SHA, "archive digest differs")
    env = os.environ.copy()
    for var in ("ELAN_TOOLCHAIN","LEAN_PATH"):
        env.pop(var, None)
    env.update(PYTHONUTF8="0", PYTHONDONTWRITEBYTECODE="1", LEAN_NUM_THREADS="1", PYTHONIOENCODING="utf-8")
    with tempfile.TemporaryDirectory(prefix="dugan-proof-") as name:
        tmp = Path(name)
        root = tmp / TOP
        files = {}
        try:
            with tarfile.open(args.archive, "r:gz") as tar:
                for member in tar:
                    parts = PurePosixPath(member.name).parts
                    need(member.isfile() and len(parts) >= 2 and parts[0] == TOP
                         and all(p not in ("", ".", "..") and ":" not in p and "\\" not in p for p in parts),
                         "invalid archive member")
                    rel = "/".join(parts[1:])
                    need(rel not in files and member.size <= 2**20, "duplicate or large member")
                    buf = tar.extractfile(member).read()
                    need(b"\r" not in buf and len(buf) == member.size, "non-LF or short member")
                    buf.decode("utf-8")
                    dest = tmp.joinpath(*parts)
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    dest.write_bytes(buf)
                    files[rel] = hashlib.sha256(buf).hexdigest()
            manifest = (root / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
            expected = {}
            for line in manifest:
                h, rel = line.split("  ", 1)
                need(re.fullmatch("[0-9a-f]{64}", h) and rel not in expected, "invalid manifest")
                expected[rel] = h
            need(expected == {k:v for k,v in files.items() if k != "SHA256SUMS.txt"}, "manifest coverage or digest")
            print("ARCHIVE_SHA256=" + digest, flush=True)
            py = [sys.executable,"-B","-S"] + (["-O"] if sys.flags.optimize else [])
            jobs = ["tools/Finite.py","tools/Classes.py"] if args.finite_only else ["tools/Accept.py"]
            for job in jobs:
                res = subprocess.run(py+[job], cwd=root, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                if res.returncode or res.stderr:
                    sys.stderr.buffer.write(res.stdout[-6000:]+res.stderr[-6000:])
                    return 1
                sys.stdout.buffer.write(res.stdout)
                sys.stdout.flush()
                if not args.finite_only:
                    need(res.stdout.decode("utf-8").splitlines()[-1] == FULL, "missing full acceptance")
            if args.finite_only:
                print("FINITE_ONLY_OK_NOT_A_KERNEL_SEAL")
        finally:
            for p in tmp.rglob("*"):
                if p.is_file():
                    p.chmod(0o644)
    return 0

if __name__ == "__main__":
    sys.exit(main())

