"""Pinned USTAR/gzip integrity and cold, isolated normal / optimized replay for AichingerHauserDimDichotomy_Phase2_Lean4."""
import gzip
import hashlib
import io
import os
from pathlib import Path, PurePosixPath
import subprocess
import sys
import tarfile
import tempfile

NAME = "AichingerHauserDimDichotomy_Phase2_Lean4"
ARCH = "1f44b61ea886ec5499d4263c56b042822f31a85ba415d435c288f5687511d7db"
MAN = "b7bce79494ccb1005c81732bf99c200a888653cc5af3f676c5bf3cdba15b59d2"


def check(test, message):
    if not test:
        raise RuntimeError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    check(sys.version_info >= (3, 9), "Python 3.9+ required")
    home = Path(__file__).resolve().parent
    path = home / (NAME + ".tar.gz")
    raw = path.read_bytes()
    check(sha(raw) == ARCH and raw[4:8] == bytes(4), "archive hash/header")
    files = {}
    with tarfile.open(fileobj=io.BytesIO(gzip.decompress(raw)), mode="r:") as tar:
        for entry in tar:
            rel = entry.name[len(NAME) + 1 :]
            p = PurePosixPath(rel)
            check(
                entry.name.startswith(NAME + "/")
                and p.as_posix() == rel
                and rel
                and not p.is_absolute()
                and not {"..", ".", ".lake", "__pycache__"}.intersection(p.parts)
                and "\\" not in rel
                and ":" not in rel
                and rel not in files,
                "member path",
            )
            check(
                entry.isfile()
                and entry.mode == 0o644
                and entry.uid == entry.gid == entry.mtime == 0
                and entry.uname == entry.gname == "",
                "USTAR policy",
            )
            content = tar.extractfile(entry).read()
            check(b"\r" not in content and b"\x00" not in content, "not LF text")
            files[rel] = content
    sums = files["SHA256SUMS.txt"]
    check(sha(sums) == MAN, "manifest anchor")
    expected = [s.split("  ", 1) for s in sums.decode("ascii").splitlines()]
    check(sorted(k for _, k in expected) == sorted(set(files) - {"SHA256SUMS.txt"}), "manifest scope")
    for h, rel in expected:
        check(sha(files[rel]) == h, rel)
    check(files["lean-toolchain"] == b"leanprover/lean4:v4.34.1\n", "pin")
    env = dict(os.environ)
    env.pop("ELAN_TOOLCHAIN", None)
    env.update(LEAN_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    signatures = []
    for label, flags in (("regular", []), ("optimized", ["-O"])):
        print("MODE " + label, flush=True)
        with tempfile.TemporaryDirectory(prefix="ah_verify_") as temp:
            root = Path(temp)
            for rel, content in files.items():
                f = root.joinpath(*PurePosixPath(rel).parts)
                f.parent.mkdir(exist_ok=True, parents=True)
                f.write_bytes(content)
            out = subprocess.run(
                [sys.executable, "-B", "-S"] + flags + ["tools/Accept.py"],
                cwd=root,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
            )
            print(out.stdout.decode("utf-8"), end="", flush=True)
            check(out.returncode == 0, label + " acceptance failed")
            for rel, data in files.items():
                check((root / rel).read_bytes() == data, "source mutated: " + rel)
            signatures.append(out.stdout)
    check(signatures[0] == signatures[1] and path.read_bytes() == raw, "replay drift")
    print("DUAL_OUTPUT_BYTE_IDENTICAL; SOURCE_BYTE_IDENTICAL; ARCHIVE_SHA256=" + ARCH)


if __name__ == "__main__":
    main()
