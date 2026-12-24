"""Public standalone archive and dual-mode verifier for CaiWseIrrational_R2_Lean4."""
import hashlib
import json
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

TOP = "CaiWseIrrational_R2_Lean4"
ARCHIVE_SHA = "000bf635e23eaaacf1f278286c9defea4d32a8b641a6e20eb62f16df8d2a23db"
MANIFEST_SHA = "ca078de1790d6869bc90749cf39180b29bbbedaf4d9355fa3760dc55ec840611"
MATH_SHA = "43d6fc8eb7ff10b8b0f8ce08510d209f0959355f38c6d780dc2dd7e021859ad2"


class VerificationError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise VerificationError(msg)


def sha256_hex(data):
    return hashlib.sha256(data).hexdigest()


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    require(sys.version_info >= (3, 9), "Python >= 3.9 required")
    args = sys.argv[1:]
    run_kernel = "--kernel" in args
    rest = [a for a in args if a != "--kernel"]
    require(len(rest) <= 1, "usage: verify_cai_wse_irrational.py [--kernel] [archive]")
    archive = Path(rest[0]) if rest else Path(__file__).resolve().with_name(TOP + ".tar.gz")
    blob = archive.read_bytes()
    require(sha256_hex(blob) == ARCHIVE_SHA, "archive SHA-256 mismatch")

    table = {}
    with tarfile.open(str(archive), "r:gz") as tf:
        for m in tf.getmembers():
            require(m.isfile(), "non-regular tar member: " + m.name)
            parts = m.name.split("/")
            require(len(parts) >= 2 and parts[0] == TOP, "unexpected path: " + m.name)
            rel = "/".join(parts[1:])
            body = tf.extractfile(m).read()
            require(b"\r" not in body, "CR found in " + rel)
            table[rel] = body

    require(len(table) == 26, "expected 26 files")
    manifest = table["SHA256SUMS.txt"]
    expected_lines = [sha256_hex(table[k]) + "  " + k + "\n" for k in sorted(table) if k != "SHA256SUMS.txt"]
    require(manifest == "".join(expected_lines).encode("utf-8"), "SHA256SUMS.txt mismatch")
    require(sha256_hex(manifest) == MANIFEST_SHA, "manifest digest mismatch")

    math_files = sorted(k for k in table if k == "CaiWse.lean" or (k.startswith("CaiWse/") and k.endswith(".lean")))
    math_stamp = "".join(k + ":" + sha256_hex(table[k]) + "\n" for k in math_files)
    require(len(math_files) == 14 and sha256_hex(math_stamp.encode("utf-8")) == MATH_SHA, "math modules digest mismatch")
    require(json.loads(table["lake-manifest.json"].decode("utf-8"))["packages"] == [], "packages must be empty")
    require(table["lean-toolchain"] == b"leanprover/lean4:v4.34.1\n", "toolchain mismatch")

    print("ARCHIVE_SHA256=" + ARCHIVE_SHA)
    print("MANIFEST_25_OK=" + MANIFEST_SHA)
    print("MATH_14_MODULES_OK=" + MATH_SHA)

    with tempfile.TemporaryDirectory(prefix="cai_wse_verify_") as tmp:
        root = Path(tmp)
        for rel, body in table.items():
            dst = root.joinpath(*rel.split("/"))
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes(body)
        entries = ["exact_check.py"] + (["accept.py"] if run_kernel else [])
        for entry in entries:
            outs = []
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                proc = subprocess.run([sys.executable] + flags + [entry], cwd=str(root),
                                      stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=7200)
                if proc.returncode != 0 or proc.stderr:
                    raise VerificationError(entry + " failed rc=" + str(proc.returncode))
                outs.append(proc.stdout)
            require(outs[0] == outs[1] and bool(outs[0]), "dual-mode mismatch in " + entry)
            print(entry + " dual_rc=0 bytes=" + str(len(outs[0])) + " sha256=" + sha256_hex(outs[0]))
        for rel, body in table.items():
            require(root.joinpath(*rel.split("/")).read_bytes() == body, "POST mutation detected: " + rel)
    require(archive.read_bytes() == blob, "archive modified")
    print("CAI_WSE_PUBLIC_WRAPPER_OK")


if __name__ == "__main__":
    main()
