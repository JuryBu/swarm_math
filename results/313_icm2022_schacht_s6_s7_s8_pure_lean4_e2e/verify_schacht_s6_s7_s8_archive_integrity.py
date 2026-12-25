"""Fast zero-dependency archive & tree integrity verifier for Schacht S6-S8 pure Lean 4.34.1 E2E."""
import hashlib
import os
import pathlib
import re
import subprocess
import sys
import tarfile
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def parse_prefix_tree(data):
    # Prefix encoding: '.' is closed leaf, '0'-'3' is internal split node with 2 children
    idx = [0]
    n = len(data)

    def walk(depth):
        require(idx[0] < n, "truncated_tree")
        ch = data[idx[0]]
        idx[0] += 1
        if ch == 46:
            return 1, depth
        require(48 <= ch <= 51, "bad_split_axis")
        l_leaves, l_dep = walk(depth + 1)
        r_leaves, r_dep = walk(depth + 1)
        return l_leaves + r_leaves, max(l_dep, r_dep)

    leaves, max_depth = walk(0)
    require(idx[0] == n, "trailing_tree_bytes")
    return leaves, max_depth


def check_core(base_dir):
    tgz = base_dir.joinpath("SchachtP34_S6S7S8_Lean4_E2E.tar.gz")
    vpy = base_dir.joinpath("verify_schacht_s6_s7_s8_lean4_e2e.py")
    tgz_bytes = tgz.read_bytes()
    vpy_bytes = vpy.read_bytes()
    require(len(tgz_bytes) == 182613, "tgz_len")
    require(hashlib.sha256(tgz_bytes).hexdigest() ==
            "bd229c551780aad20e938acf231d5cd9de2cc77a15f7b2bf3436591606e7bc15", "tgz_sha")
    require(len(vpy_bytes) == 12291, "vpy_len")
    require(hashlib.sha256(vpy_bytes).hexdigest() ==
            "b0e015c895f4739f9d13f4558f1a50baa352bb9a258736fdf354da6926851846", "vpy_sha")

    lean_cnt = 0
    tree_specs = {
        "S6.tree": (2038, 29, "c61ebe65d223000060df580505d02c87885385c5e42cb6558fc9d0a171364430"),
        "S7.tree": (72, 17, "94882fdfc084d7993faa10e668b2cfe4d7c33eb366aad7221919217b681ab778"),
        "S8.tree": (14, 10, "f37ffb0b74acaeb4561daa117d27294115610006d0d5e8f4b87700f474e76dcc"),
    }
    trees_seen = 0
    toolchain_ok = False
    forb_words = ("sorry", "axiom", "unsafe", "native_decide")
    forb_pats = [re.compile(r"(?<![A-Za-z0-9_])" + w + r"(?![A-Za-z0-9_])") for w in forb_words]

    with tarfile.open(tgz, "r:gz") as tf:
        for mem in tf.getmembers():
            if not mem.isfile():
                continue
            parts = mem.name.split(chr(47))
            leaf_name = parts[-1]
            raw = tf.extractfile(mem).read()
            if leaf_name == "lean-toolchain":
                require(raw == b"leanprover" + bytes([47]) + b"lean4:v4.34.1" + bytes([10]), "toolchain")
                toolchain_ok = True
            elif leaf_name in tree_specs:
                exp_leaves, exp_depth, exp_sha = tree_specs[leaf_name]
                require(hashlib.sha256(raw).hexdigest() == exp_sha, "tree_sha_" + leaf_name)
                lv, dp = parse_prefix_tree(raw)
                require((lv, dp) == (exp_leaves, exp_depth), "tree_stats_" + leaf_name)
                trees_seen += 1
            elif leaf_name.endswith(".lean"):
                lean_cnt += 1
                txt = raw.decode("utf-8")
                for ln in txt.splitlines():
                    s = ln.strip()
                    if s.startswith("import "):
                        mod = s.split()[1]
                        ok_mod = (mod == "Init" or mod.startswith("Init.")
                                  or mod.startswith("Core.") or mod.startswith("Stars."))
                        require(ok_mod, "pure_init_import")
                for pat in forb_pats:
                    require(pat.search(txt) is None, "forbidden_word")
                require("@[extern" not in txt and "._unsafe_rec" not in txt, "forbidden_attr")
    require(toolchain_ok and trees_seen == 3 and lean_cnt == 101, "archive_counts")
    total_leaves = sum(v[0] for v in tree_specs.values())
    require(total_leaves == 2124, "total_2124_leaves")
    return lean_cnt, total_leaves


MUTANTS = [
    ("require(len(tgz_bytes) == 182613", "require(len(tgz_bytes) == 182612"),
    ("require(total_leaves == 2124", "require(total_leaves == 2125"),
    ("and lean_cnt == 101", "and lean_cnt == 100"),
    ("if ch == 46:", "if ch == 47:"),
    ("require(48 <= ch <= 51", "require(48 <= ch <= 49"),
    ("exp_leaves, exp_depth, exp_sha = tree_specs[leaf_name]",
     "exp_leaves, exp_depth, exp_sha = (0, 0, tree_specs[leaf_name][2])"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 3 and sys.argv[1] == "--probe":
        try:
            check_core(pathlib.Path(sys.argv[2]))
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    base_dir = pathlib.Path(__file__).resolve().parent
    res = check_core(base_dir)
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe", os.fspath(base_dir)]
                r = subprocess.run(cmd, capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("ICM 2022 Schacht S6-S8 pure Lean 4.34.1 archive integrity OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
