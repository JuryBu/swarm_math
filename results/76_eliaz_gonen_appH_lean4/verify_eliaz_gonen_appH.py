"""Verify the pinned source archive, then replay both isolated acceptance modes."""
import sys
import os
import hashlib
import re
import subprocess
import tarfile
import tempfile
from pathlib import Path

ARCHIVE = "EliazGonenAppH_Lean4.tar.gz"
DIR = "EliazGonenAppH_Lean4"
ARCHIVE_HASH = "4bd77835c35bc11eaf4e74f43f3f0704086a5c978b578cf2eb5a0b58e8051710"
ARCHIVE_SIZE = 89573
SENTINEL = b"ELIAZ_GONEN_APP_H_VERIFIED"

def need(ok, reason):
    if not ok:
        raise ValueError(reason)

def sha(blob):
    return hashlib.sha256(blob).hexdigest()

def unpack(archive, target):
    payload = archive.read_bytes()
    need(len(payload) == ARCHIVE_SIZE and sha(payload) == ARCHIVE_HASH, "archive size or SHA256 mismatch")
    seen = {}
    casefolded = set()
    with tarfile.open(str(archive), "r:gz", encoding="ascii", errors="strict") as tar:
        for member in tar:
            parts = member.name.split("/")
            need(member.isfile() and member.type == tarfile.REGTYPE and not member.pax_headers and len(parts) >= 2 and parts[0] == DIR, "nonregular or unexpected member")
            need(all(re.fullmatch(r"[A-Za-z0-9_.-]+", comp) and comp not in (".", "..") and not comp.endswith(".") for comp in parts), "invalid path")
            need(member.uid == 0 and member.gid == 0 and member.uname == "" and member.gname == "" and member.mtime == 0, "noncanonical owner or timestamp")
            name = "/".join(parts[1:])
            need(name.casefold() not in casefolded, "duplicate or case alias")
            casefolded.add(name.casefold())
            data = tar.extractfile(member).read()
            need(len(data) == member.size and b"\r" not in data, "noncanonical source")
            if name.endswith(".lean"):
                need(data.startswith(b"module\n"), "missing module header")
            seen[name] = data
    need("SHA256SUMS.txt" in seen, "missing manifest")
    manifest = {}
    for line in seen["SHA256SUMS.txt"].decode("ascii").splitlines():
        h, name = line.split("  ", 1)
        need(re.fullmatch(r"[a-f0-9]{64}", h) and name not in manifest, "bad manifest")
        manifest[name] = h
    need(set(seen) == set(manifest).union({"SHA256SUMS.txt"}), "manifest coverage mismatch")
    for name, data in seen.items():
        if name != "SHA256SUMS.txt":
            need(sha(data) == manifest[name], "member SHA256 mismatch")
        dst = target.joinpath(*name.split("/"))
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(data)
    return len(seen)

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    need(sys.version_info[:2] >= (3, 9), "Python 3.9+ required")
    need(len(sys.argv) <= 2, "usage: verify_eliaz_gonen_appH.py [archive]")
    archive = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).resolve().with_name(ARCHIVE)
    env = dict(os.environ)
    env.update(PYTHONUTF8="0", PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="cp936")
    env.pop("ELAN_TOOLCHAIN", None)
    previous = None
    with tempfile.TemporaryDirectory() as directory:
        for i, mode in enumerate(([], ["-O"])):
            root = Path(directory).joinpath("pass"+str(i), DIR)
            count = unpack(archive, root)
            p = subprocess.run([sys.executable, "-B", "-S"]+mode+[str(root.joinpath("tools","Accept.py"))],
                               cwd=str(root), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            need(p.returncode == 0 and p.stderr == b"", "accept failed: "+p.stderr[-1600:].decode("utf-8","replace"))
            out = p.stdout
            need(b"\r" not in out and out.endswith(SENTINEL+b"\n") and out.splitlines().count(SENTINEL)==1, "missing or malformed seal")
            for marker in (b"PRE SHA256SUMS.txt bad=0", b"LEANCHECKER 54/54", b"OWNERS 54 ", b"FORBIDDEN 0",
                           b"HEADLINES all=PASS mismatch=4/4", b"PHYSICAL_LEAN_MUTATIONS targeted=42/42",
                           b"SWITCH_INPUT_MUTATIONS 8/8; total=50", b"PRIVATE_AXIOM_CANARIES 2/2; CLEAN_REBUILD verified",
                           b"FINITE profiles=19178 strict=32 mutations=12/12", b"POST SHA256SUMS.txt bad=0"):
                need(marker in out, "incomplete acceptance trace")
            if previous is not None:
                need(out == previous, "normal and optimized outputs differ")
            previous = out
    print("ARCHIVE SHA256="+ARCHIVE_HASH+" members="+str(count))
    print("DUAL_MODE same_stdout_sha256="+sha(previous)+" bytes="+str(len(previous))+" stderr=0")
    sys.stdout.flush()
    sys.stdout.buffer.write(previous)
    sys.stdout.buffer.flush()
    return 0

if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, tarfile.TarError) as error:
        print("Verification failed: "+str(error), file=sys.stderr)
        sys.exit(1)

