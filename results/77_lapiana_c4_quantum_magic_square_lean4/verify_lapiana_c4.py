"""Offline replay wrapper for the LaPianaC4Thm33_Lean4 pure-Init Lean 4.34.1 archive (Python >=3.9)."""
import hashlib
import os
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path, PurePosixPath


class CheckError(Exception):
    pass


def need(q, msg):
    if not q:
        raise CheckError(msg)


TOP = "LaPianaC4Thm33_Lean4"
ARCHIVE_SHA256 = "80a09089eb50ff0246aac9768b253b88032b16f06ee0f96f289035aab9efb39c"


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    need(sys.version_info[:2] >= (3, 9), "Python >=3.9 required")
    path = Path(__file__).resolve().with_name(TOP + ".tar.gz")
    need(hashlib.sha256(path.read_bytes()).hexdigest() == ARCHIVE_SHA256, "archive digest mismatch")
    with tempfile.TemporaryDirectory() as td:
        dest = Path(td)
        seen = set()
        with tarfile.open(path, "r:gz") as f:
            total = 0
            for item in f:
                name = item.name
                p = PurePosixPath(name)
                need(
                    name not in seen
                    and p.parts
                    and p.parts[0] == TOP
                    and not p.is_absolute()
                    and ".." not in p.parts
                    and "\\" not in name
                    and ":" not in name
                    and str(p) == name,
                    "unsafe tar path",
                )
                seen.add(name)
                need(item.isfile() or item.isdir(), "nonregular tar member")
                total += item.size
                need(total < 10_000_000 and len(seen) < 1000, "unexpected archive size")
                out = dest.joinpath(*p.parts)
                if item.isdir():
                    out.mkdir(parents=True, exist_ok=True)
                else:
                    out.parent.mkdir(parents=True, exist_ok=True)
                    with f.extractfile(item) as stream:
                        out.write_bytes(stream.read())
        wd = dest / TOP
        emitted = []
        for options in (["-B", "-S"], ["-B", "-S", "-O"]):
            r = subprocess.run(
                [sys.executable] + options + ["Accept.py"],
                cwd=wd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=2400,
                env=dict(os.environ, PYTHONIOENCODING="utf-8"),
            )
            need(
                r.returncode == 0 and r.stderr == b"",
                "accept failed: " + (r.stdout + r.stderr).decode("utf-8", errors="replace")[-2600:],
            )
            emitted.append(r.stdout)
        need(
            emitted[0] == emitted[1] and emitted[0].endswith(b"LAPIANA_C4_GRAM_CERTIFICATES_PASSED\n"),
            "dual-mode output differs or missing sentinel",
        )
        sys.stdout.write(emitted[0].decode("utf-8"))
        print("accept bytes=%d sha256=%s identical modes" % (len(emitted[0]), hashlib.sha256(emitted[0]).hexdigest()))
        print("LAPIANA_C4_ARCHIVE_REPLAY_VERIFIED")


if __name__ == "__main__":
    main()
