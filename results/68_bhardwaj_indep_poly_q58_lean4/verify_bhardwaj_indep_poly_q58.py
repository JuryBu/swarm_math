"""Verify the sealed Bhardwaj archive. Python 3.9+, stdlib only; no downloads."""
import gzip
import hashlib
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import tarfile
import tempfile


ARCHIVE = "BhardwajIndepPolyQ58_R2_Lean4"
EXPECTED = "995c8b87e6bc2f03b5dfcb28569dbcafbfb15588eaea0dcbcc797d5e90928646"


class CheckError(Exception):
    pass


def check(value, text):
    if not value:
        raise CheckError(text)


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def extract(archive, target):
    seen = set()
    total = 0
    with gzip.open(archive, "rb") as stream, tarfile.open(fileobj=stream, mode="r|") as tar:
        for item in tar:
            name = PurePosixPath(item.name)
            check(item.isfile() and not name.is_absolute() and len(name.parts) > 1
                  and name.parts[0] == ARCHIVE and all(x not in (".", "..", "") for x in name.parts)
                  and name.as_posix() == item.name and ":" not in item.name and "\\" not in item.name
                  and item.name not in seen, "invalid tar member")
            check(0 <= item.size <= 16*1024*1024, "invalid member size")
            total += item.size
            check(total <= 64*1024*1024, "unpacked size limit")
            seen.add(item.name)
            p = target.joinpath(*name.parts)
            p.parent.mkdir(exist_ok=True, parents=True)
            with tar.extractfile(item) as fin, p.open("xb") as fout:
                shutil.copyfileobj(fin, fout)
            check(p.stat().st_size == item.size, "incomplete member")
    root = target/ARCHIVE
    contents = set()
    for line in (root/"SHA256SUMS.txt").read_text(encoding="ascii").splitlines():
        digest, rel = line.split("  ", 1)
        key = ARCHIVE+"/"+rel
        check(key in seen and key not in contents and len(digest) == 64 and sha(root/rel) == digest,
              "manifest mismatch: "+rel)
        contents.add(key)
    check(seen == contents | {ARCHIVE+"/SHA256SUMS.txt"}, "manifest coverage")
    check((root/"lean-toolchain").read_text(encoding="ascii").strip() == "leanprover/lean4:v4.34.1",
          "incorrect Lean pin")
    return root


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    check(sys.version_info[:2] >= (3, 9), "Python >= 3.9 required")
    positional = list(sys.argv[1:])
    mode = []
    if "--evidence" in positional:
        mode = ["--evidence"]
        positional.remove("--evidence")
    check(len(positional) <= 1, "usage: verify_bhardwaj_indep_poly_q58.py [archive.tar.gz] [--evidence]")
    archive = Path(positional[0]) if positional else Path(__file__).resolve().with_name(ARCHIVE+".tar.gz")
    check(archive.is_file() and sha(archive) == EXPECTED, "archive SHA256 mismatch")
    with tempfile.TemporaryDirectory(prefix="verify_bh_") as temp:
        d = Path(temp)
        root = extract(archive, d)
        shutil.copy2(root/"lean-toolchain", d/"lean-toolchain")
        try:
            env = os.environ.copy()
            env.pop("ELAN_TOOLCHAIN", None)
            env.update(PYTHONUTF8="0", LEAN_NUM_THREADS="1")
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            return subprocess.run([sys.executable]+flags+["tools/Accept.py"]+mode, cwd=root, env=env).returncode
        finally:
            for p in d.rglob("*"):
                if p.is_file():
                    p.chmod(0o644)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except CheckError as err:
        print("CHECK_FAILED: "+str(err))
        sys.exit(1)

