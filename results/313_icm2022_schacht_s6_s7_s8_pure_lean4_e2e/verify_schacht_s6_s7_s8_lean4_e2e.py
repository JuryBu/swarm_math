import hashlib
import json
import os
import pathlib
import re
import subprocess
import sys
import tarfile
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

P = pathlib.Path
NL = chr(10)
MODE = {"normal": 0, "optimized": 1}
ALLOW = {"propext", "Quot.sound", "Classical.choice"}
BAD = {"sorry", "admit", "axiom", "unsafe", "native_decide", "implemented_by", "extern"}
ROOT = "SchachtP34_S6S7S8_Lean4_E2E"
DIGEST = "86fad8257c5dda7a545cbddceb7b0d293300ade57eb9cdc184e4786d516c1106"


def need(ok, why):
    if not ok:
        raise RuntimeError(str(why))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def extract(tgz, temp):
    names = set()
    with tarfile.open(tgz, "r:gz") as tar:
        for m in tar:
            parts = pathlib.PurePosixPath(m.name).parts
            need(m.isfile() and parts and parts[0] == ROOT and len(parts) >= 2, "invalid archive file")
            need(all(re.fullmatch("[A-Za-z0-9_.-]+", p) and p not in (".", "..") for p in parts), "name")
            need(m.name == pathlib.PurePosixPath(*parts).as_posix() and m.name not in names, "duplicate or alias")
            names.add(m.name)
            dest = temp.joinpath(*parts)
            dest.parent.mkdir(parents=True, exist_ok=True)
            with tar.extractfile(m) as f:
                dest.write_bytes(f.read())
    return temp.joinpath(ROOT)


def call(args, cwd, env, expected=0):
    r = subprocess.run(args, cwd=cwd, env=env, capture_output=True, timeout=14400)
    msg = (r.stdout + r.stderr).decode("utf-8", "replace")
    need(r.returncode == expected, (args[:3], r.returncode, msg[-4000:]))
    return msg.replace(chr(13) + NL, NL)


def source_path(home, mod):
    return home.joinpath(*mod.split(".")).with_suffix(".lean")


def audit_source(s):
    ids = set(re.findall("[A-Za-z_][A-Za-z_0-9]*", s))
    need(not ids.intersection(BAD) and "._unsafe_rec" not in s, "forbidden source")
    for row in s.splitlines():
        if row.startswith("import "):
            need(row == "import Init" or row.startswith("import Core."), "unexpected import")


def check_bytes(p):
    src = p.read_bytes()
    need(src.isascii() and bytes([13]) not in src and src.endswith(bytes([10])), "source encoding")
    need(max(map(len, src.splitlines())) <= 115, "line width")
    need(all(bytes([i]) not in src for i in (47, 92)) and bytes([42, 42]) not in src, "source characters")


def archive_files(home):
    return {p.relative_to(home).as_posix(): sha(p.read_bytes()) for p in home.rglob("*") if p.is_file()}


def sweep(home, n):
    expected = {
        5: (2038, 29, "c61ebe65d223000060df580505d02c87885385c5e42cb6558fc9d0a171364430"),
        6: (72, 17, "94882fdfc084d7993faa10e668b2cfe4d7c33eb366aad7221919217b681ab778"),
        7: (14, 10, "f37ffb0b74acaeb4561daa117d27294115610006d0d5e8f4b87700f474e76dcc")
    }
    core = home.joinpath("Core")
    subs = {}
    joins = {}
    for path in sorted(core.glob("Compact"+str(n)+"X*.lean")):
        for decl in path.read_text(encoding="utf-8").split("def tc")[1:]:
            head, expr = decl.split(": Tree :=", 1)
            i = int(head.split("_")[1].strip())
            need(i not in subs, "duplicate subtree")
            term = expr.split("theorem")[0]
            codes = re.findall("[.]leaf|[.]node [.]([xyst])", term)
            subs[i] = bytes(48+"xyst".index(x) if x else 46 for x in codes)
    seal = core.joinpath("Seal"+str(n)+".lean").read_text(encoding="utf-8")
    for line in seal.splitlines():
        if ":= join _ ." in line:
            i = int(line.split("_")[1].split()[0])
            ending = line.split(":= join _ .")[1].split()
            axis = "xyst".index(ending[0])
            need(ending[1:] == ["hc"+str(n)+"_"+str(2*i), "hc"+str(n)+"_"+str(2*i+1)], "children")
            need(i not in joins and i not in subs, "duplicate branch")
            joins[i] = 48+axis
    used = set()
    def tree(i):
        used.add(i)
        if i in subs:
            return subs[i]
        return bytes([joins[i]])+tree(2*i)+tree(2*i+1)
    raw = tree(1)
    need(used == set(joins).union(subs), "unreachable nodes")
    need(raw == home.joinpath("certificates", "S"+str(n+1)+".tree").read_bytes(), "tree encoding")
    it = iter(raw)
    stats = [0,0]
    def visit(box, depth):
        op = next(it)
        if op == 46:
            stats[0] += 1
            stats[1] = max(depth, stats[1])
            return
        j = op-48
        need(0 <= j < 4, "axis")
        lo, hi = box[j]
        mid, rem = divmod(lo+hi, 2)
        need(rem == 0 and lo < mid < hi, "exact closed midpoint")
        visit(box[:j]+((lo, mid),)+box[j+1:], depth+1)
        visit(box[:j]+((mid, hi),)+box[j+1:], depth+1)
    visit(((0,1<<30),)*4, 0)
    need(next(it, None) is None, "extra tokens")
    need(tuple(stats+[sha(raw)]) == expected[n], "certificate identity")


def verify(home, ev, mode):
    td = home.joinpath("tools")
    man = td.joinpath("Sources.json").read_bytes()
    need(sha(man) == DIGEST, "source manifest digest")
    inv = json.loads(man)
    got = archive_files(home)
    skips = {p for p in got if pathlib.PurePosixPath(p).parts[0] == "evidence"}
    skips.update(pathlib.PurePosixPath("tools", f).as_posix() for f in ("Accept.py", "Sources.json"))
    need({p: h for p, h in got.items() if p not in skips} == inv, "source inventory")
    need(P(__file__).read_bytes() == td.joinpath("Accept.py").read_bytes(), "verifier identity")
    check_bytes(td.joinpath("Accept.py"))
    for n in (5, 6, 7):
        sweep(home, n)
    mods = sorted("Core." + p.stem for p in home.joinpath("Core").glob("*.lean"))
    for mod in mods:
        audit_source(source_path(home, mod).read_text(encoding="utf-8"))
    pin = home.joinpath("lean-toolchain").read_text(encoding="ascii").strip()
    need(pin == "leanprover" + chr(47) + "lean4:v4.34.1", "toolchain")
    env = dict(os.environ, ELAN_TOOLCHAIN=pin, PYTHONDONTWRITEBYTECODE="1")
    env["LEAN_NUM_THREADS"] = os.environ.get("SCHACHT_THREADS", "3")
    env.pop("LEAN_PATH", None)
    ver = call(["lean", "--version"], home, env)
    need("version 4.34.1," in ver, "compiler version")
    need(not home.joinpath(".lake").exists(), "not a cold extraction")
    stamp = time.perf_counter_ns
    phases = {}
    tic = stamp()
    cold = call(["lake", "build", "--no-cache", "--wfail"], home, env)
    need("Build completed successfully" in cold and "warning:" not in cold.lower(), "build")
    phases["cold_ns"] = stamp()-tic
    ev.joinpath("cold.log").write_bytes(cold.encode())
    oleans = home.joinpath(".lake", "build", "lib", "lean")
    for m in mods:
        need(oleans.joinpath(*m.split(".")).with_suffix(".olean").is_file(), m + " not built")
    workers = max(1, min(3, int(env["LEAN_NUM_THREADS"])))
    groups = [mods[i::workers] for i in range(workers)]
    tic = stamp()
    def replay(ms):
        return call(["lake", "env", "leanchecker", "-v"] + ms, home, dict(env, LEAN_NUM_THREADS="1"))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        logs = "".join(pool.map(replay, groups))
    phases["replay_ns"] = stamp()-tic
    rows = [z[10:] for z in logs.splitlines() if z.startswith("replaying ")]
    need(set(rows) == set(mods) and len(rows) == len(mods), "kernel replay incomplete")
    ev.joinpath("replay.log").write_bytes(logs.encode())
    env.update(LEAN_PATH=str(oleans), LEAN_NUM_THREADS="1")
    audit = td.joinpath("Owner.txt").read_text(encoding="utf-8")
    src = "import Lean" + NL + "".join("import " + m + NL for m in mods) + audit
    probe = ev.joinpath("Owner.lean")
    probe.write_bytes(src.encode("utf-8"))
    tic = stamp()
    owners = call(["lean", "-j1", "-DautoImplicit=false", "-DwarningAsError=true", str(probe)], ev, env)
    phases["owners_ns"] = stamp()-tic
    ev.joinpath("owners.log").write_bytes(owners.encode())
    rows = [z.split("|") for z in owners.splitlines() if z.count("|") == 2]
    need({r[0] for r in rows} == set(mods), "all-module ownership")
    need(len({r[1] for r in rows}) == len(rows), "duplicate owner")
    need(all("._unsafe_rec" not in n and set(filter(None, deps.split(","))) <= ALLOW
             for m, n, deps in rows), "owner dependencies")
    keys = json.loads(td.joinpath("Keys.json").read_bytes())
    need(set(keys["names"]) <= {r[1] for r in rows}, "required theorem missing")
    marker = "BLACKBOX_FIELDS=" + str(keys["obligations"])
    need(marker in owners.splitlines(), "residual inventory")
    cases = json.loads(td.joinpath("Controls.json").read_bytes())
    need(len(cases) >= 25 and len({r[0] for r in cases}) == len(cases), "mutation inventory")
    need(len({tuple(r[1:]) for r in cases}) == len(cases), "duplicate mutation")
    def reject(row):
        tag, mod, decl, old, new = row
        raw = source_path(home, mod).read_text(encoding="utf-8")
        part = raw.index(decl)
        boundary = re.search("(?m)^(?:theorem |def |inductive |structure |end )", raw[part+len(decl):])
        end = part + len(decl) + boundary.start() if boundary else len(raw)
        cut = raw[part:end]
        need(cut.count(old) == 1 and old != new, "mutation anchor " + tag)
        changed = raw[:part] + cut.replace(old, new) + raw[end:]
        with tempfile.TemporaryDirectory() as tmp:
            p = P(tmp).joinpath("Changed.lean")
            p.write_bytes(changed.encode("utf-8"))
            cmd = ["lean", "-j1", "-DautoImplicit=false", "-DwarningAsError=true", str(p)]
            out = call(cmd, tmp, env, 1).replace(str(p), "Changed.lean")
        low = out.lower()
        need(not any(k in low for k in ("timed out", "timeout", "maximum number of heartbeats",
            "maximum recursion depth", "out of memory", "stack overflow", "resource exhausted")), tag)
        rx = "Changed[.]lean:([0-9]+):[0-9]+: error(?:[(][^)]*[)])?:"
        first = re.search(rx, out)
        need(first is not None, tag + " missing diagnostic")
        line = int(first.group(1))
        need(raw[:part].count(NL)+1 <= line <= raw[:end].count(NL)+1, tag + " off target")
        block = re.split("Changed[.]lean:[0-9]+:[0-9]+:", out[first.end():], maxsplit=1)[0].lower()
        bad = ("unknown identifier", "unexpected token", "unknown constant", "unknown module",
               "invalid field", "failed to open", "permission denied", "unknown tactic", "expected token")
        good = ("type mismatch", "unsolved goals", "failed to prove", "is not definitionally equal",
                "failed for proposition", "tactic", "grind` failed", "omega could not prove",
                "failed to synthesize a contradictory relation")
        need(not any(z in block for z in bad) and any(z in block for z in good), (tag, block[:350]))
        ev.joinpath(tag+".log").write_bytes(out.encode("utf-8"))
        return [tag, sha(raw.encode()), sha(changed.encode()), sha(out.encode())]
    tic = stamp()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        receipts = list(pool.map(reject, cases))
    phases["mutations_ns"] = stamp()-tic
    ev.joinpath("times.json").write_bytes(json.dumps(phases, indent=2).encode("ascii") + bytes([10]))
    ev.joinpath("mutations.json").write_bytes(json.dumps(receipts, indent=2).encode("ascii") + bytes([10]))
    print("Lean 4.34.1; cold build, module positives and kernel replays", len(mods))
    print("Owned declarations", len(rows), "private", sum(r[1].startswith("_private.") for r in rows))
    print("Forbidden 0; unsafe_rec 0;", marker)
    print("Physical source mutations rejected", len(receipts))
    print("S6 2038 depth29; S7 72 depth17; S8 14 depth10; 2124 closed leaves")
    print("R26_A855_FINITE_PALETTE_E2E")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    need(len(sys.argv) == 3 and sys.argv[2] in MODE, "expected archive and mode")
    mode = sys.argv[2]
    need(sys.flags.optimize == MODE[mode], "wrong interpreter mode")
    check_bytes(P(__file__))
    with tempfile.TemporaryDirectory(prefix="schacht-") as tmp:
        ev = P(os.environ.get("SCHACHT_EVIDENCE", str(P(tmp).joinpath("results")))).resolve()
        ev.mkdir(parents=True, exist_ok=True)
        verify(extract(P(sys.argv[1]).resolve(), P(tmp)), ev, mode)


if __name__ == "__main__":
    main()
