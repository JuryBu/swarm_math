"""Cold dual-mode Lean 4.34.1 verifier. Optional: --evidence NEW_DIRECTORY."""
import argparse
import ast
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
ARCH = 'KalaiBinaryCut21328Core_Lean4.tar.gz'
ARCH_SHA = 'bc17bd3ae5fb24bb5deed05678814dee0654c9756deaaad65c53d70d9d9141e2'
MODULES = (
    'Lift Codec Examples Mobius Product ProductOrder ProductGrade Euler '
    'Positive Roots Algebra Machin Constants Certificates Ceiling Cuts '
    'Stationary'
).split()
MODS = ['Kalai.' + s for s in MODULES] + ['KalaiCore']
DECL = re.compile(
    r'^(?:(?:noncomputable|private|protected) )?'
    r'(?:theorem|def|structure|instance|abbrev|end|section|namespace)\b',
    re.M,
)
SAFE_PART = re.compile(r'[A-Za-z0-9_.-]+')
FORBIDDEN_SRC = re.compile(
    r'\b(?:sorry|admit|axiom|unsafe|native_decide)\b'
    r'|Classical\.choice|_unsafe_rec'
)
PUBLIC_AX_RE = re.compile(
    r'.* depends on axioms: \[(?:propext|Quot\.sound)'
    r'(?:, (?:propext|Quot\.sound))?\]'
)
MATH_ERR_RE = re.compile(
    r'type mismatch|unsolved goals|could not prove|proved that'
    r'|failed|not definitionally equal',
    re.I,
)
NONMATH_ERR_RE = re.compile(
    r'unknown|unexpected|time.?out|maximum recursion|heartbeat'
    r'|parser|invalid field|identifier',
    re.I,
)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def req(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def run(args, cwd, env, good=True):
    r = subprocess.run(
        args,
        cwd=str(cwd),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        timeout=180,
        check=False,
    )
    req(r.stderr == b'', 'stderr: ' + r.stderr.decode('utf-8', 'replace')[:1300])
    req(b'\r' not in r.stdout, 'CR in child stdout')
    if good:
        req(r.returncode == 0, r.stdout.decode('utf-8', 'replace')[:2400])
    else:
        req(r.returncode != 0, 'source mutation unexpectedly compiled')
    return r.stdout


def validate_self():
    b = Path(__file__).read_bytes()
    req(b.isascii() and b'\r' not in b, 'verifier is not ASCII/LF')
    nodes = list(ast.walk(ast.parse(b)))
    req(
        not any(isinstance(x, (ast.Div, ast.Assert)) for x in nodes),
        'forbidden syntax',
    )
    req(
        not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in nodes),
        'float literal',
    )


def unpack(archive, root):
    req(sha(archive.read_bytes()) == ARCH_SHA, 'archive SHA-256 mismatch')
    with tarfile.open(str(archive), 'r:gz') as t:
        seen = set()
        for m in t:
            parts = m.name.split('/')
            ok_parts = all(
                SAFE_PART.fullmatch(a) and a not in ('.', '..', '.lake')
                for a in parts
            )
            req(ok_parts, 'unsafe archive path')
            req(m.isfile() and m.name not in seen, 'not a unique regular file')
            seen.add(m.name)
            dest = root.joinpath(*parts)
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(t.extractfile(m).read())
    return sorted(seen)


def rel(mod, ext):
    return mod.replace('.', '/') + ext


def table(lines):
    return ('\n'.join(lines) + '\n').encode('utf-8')


def find_lean_tools(env):
    path_val = env.get('PATH', '')
    elan_bin = Path.home().joinpath('.elan', 'bin')
    if elan_bin.is_dir():
        eb = str(elan_bin)
        if eb not in path_val.split(os.pathsep):
            path_val = eb + os.pathsep + path_val
            env['PATH'] = path_val
    return [shutil.which(x, path=path_val) for x in ['lean', 'leanchecker']]


def worker(archive, directory):
    root = directory.joinpath('cold')
    out = directory.joinpath('evidence')
    root.mkdir(parents=True)
    out.mkdir()
    files = unpack(archive, root)
    env = os.environ.copy()
    env['ELAN_TOOLCHAIN'] = root.joinpath('lean-toolchain').read_text('ascii').strip()
    req(env['ELAN_TOOLCHAIN'] == 'leanprover/lean4:v4.34.1', 'incorrect toolchain')
    env['LEAN_PATH'] = '.'
    env['LEAN_NUM_THREADS'] = '1'
    binaries = find_lean_tools(env)
    req(all(binaries), 'install Lean 4.34.1 and put lean and leanchecker on PATH')
    lean, checker = binaries
    version = run([lean, '--version'], root, env)
    req(re.search(rb'\bversion 4\.34\.1,', version), 'incorrect lean binary')
    out.joinpath('version.txt').write_bytes(version)
    owned = {}
    source_hashes = []
    object_hashes = []
    exported = []
    for name in files:
        data = root.joinpath(name).read_bytes()
        req(b'\r' not in data, 'CR in input ' + name)
        source_hashes.append(sha(data) + '  ' + name)
    replay = []
    for mod in MODS:
        src = rel(mod, '.lean')
        obj = rel(mod, '.olean')
        p = root.joinpath(src)
        source = p.read_text('utf-8')
        imports = re.findall(r'^import ([\w.]+)$', source, re.M)
        prev = MODS[:MODS.index(mod)]
        req(
            bool(imports) and all(x == 'Init' or x in prev for x in imports),
            'foreign/forward import: ' + mod,
        )
        req(not FORBIDDEN_SRC.search(source), 'forbidden source: ' + mod)
        req(not root.joinpath(obj).exists(), 'nonempty build')
        b = run([lean, '-o', obj, src], root, env)
        req(not b, 'build diagnostics: ' + b.decode('utf-8', 'replace')[:1500])
        ob = root.joinpath(obj).read_bytes()
        req(b'_unsafe_rec' not in ob, 'unsafe recursion in ' + obj)
        object_hashes.append(sha(ob) + '  ' + obj)
        if mod != 'KalaiCore':
            ns = '.'.join(re.findall(r'^namespace ([\w.]+)$', source, re.M))
            for m in re.finditer(r'^theorem (\w+)\b', source, re.M):
                fullname = ns + '.' + m.group(1)
                owned[(mod, m.group(1))] = m.start()
                exported.append(fullname)
        r = run([checker, '-v', mod], root, env)
        req(r.decode().splitlines() == ['replaying ' + mod], 'incorrect replay coverage')
        replay.append(r.decode().strip())
    out.joinpath('source.sha256').write_bytes(table(source_hashes))
    out.joinpath('objects.sha256').write_bytes(table(object_hashes))
    out.joinpath('replay.txt').write_bytes(table(replay))
    owners = run([lean, 'tools/Owners.lean'], root, env)
    names = {}
    allowed_ax = {'', 'propext', 'Quot.sound'}
    for line in owners.decode().splitlines():
        fields = line.split('|')
        req(
            len(fields) == 5 and fields[0] == 'OWNER ' and fields[1] in MODS,
            'malformed owner: ' + line,
        )
        req(
            fields[2] not in names and set(fields[4].split(',')) <= allowed_ax,
            'forbidden owner',
        )
        names[fields[2]] = fields[3]
    req(all(names.get(x) == 'thm' for x in exported), 'export missing from inventory')
    out.joinpath('owners.txt').write_bytes(owners)
    print_lines = ['import KalaiCore'] + ['#print axioms ' + x for x in exported]
    root.joinpath('PrintPublic.lean').write_bytes(table(print_lines))
    pp = run([lean, 'PrintPublic.lean'], root, env)
    lines = pp.decode().splitlines()
    req(len(lines) == len(exported), 'missing print-axioms result')
    for x, line in zip(exported, lines):
        ok_ax = line.startswith("'" + x + "' ") and (
            line.endswith('does not depend on any axioms')
            or bool(PUBLIC_AX_RE.fullmatch(line))
        )
        req(ok_ax, 'public audit: ' + line)
    out.joinpath('public-axioms.txt').write_bytes(pp)

    mutants = json.loads(root.joinpath('tools', 'mutations.json').read_bytes())
    req(len(mutants) >= 25, 'insufficient sources')
    firsts = []
    full = []
    for i, row in enumerate(mutants, 1):
        mod = 'Kalai.' + row['module']
        src = rel(mod, '.lean')
        owner = row['owner']
        path = root.joinpath(src)
        original = path.read_bytes()
        s = original.decode()
        start = owned[(mod, owner)]
        end = DECL.search(s, s.index('\n', start)).start()
        part = s[start:end]
        cut = part.index(':=') + 2
        old, new = row['old'], row['new']
        req(part[cut:].count(old) == 1, 'mutation anchor: ' + owner)
        changed = part[:cut] + part[cut:].replace(old, new, 1)
        mutant = (s[:start] + changed + s[end:]).encode()
        req(mutant != original, 'no mutation')
        try:
            path.write_bytes(mutant)
            b = run([lean, src], root, env, False)
        finally:
            path.write_bytes(original)
        msg = b.decode()
        pat = re.compile(
            r'^' + re.escape(src) + r':(\d+):(\d+): error(?:\([^)]*\))?: ([^\n]*)',
            re.M,
        )
        m = pat.search(msg)
        req(m is not None, 'no located diagnostic: ' + msg[:850])
        number = int(m.group(1))
        first = m.group()
        lo_line = s.count('\n', 0, start) + 1
        hi_line = (s[:start] + changed).count('\n') + 1
        req(lo_line <= number <= hi_line, 'wrong rejection owner')
        req(
            bool(MATH_ERR_RE.search(first)) and not NONMATH_ERR_RE.search(first),
            'nonmathematical rejection: ' + first,
        )
        tag = '%02d' % i
        firsts.append('|'.join([tag, mod + '.' + owner, sha(mutant), first, row['reason']]))
        full.append(tag + ' ' + mod + '.' + owner + '\n' + msg)
    out.joinpath('mutations.txt').write_bytes(table(firsts))
    out.joinpath('mutation-diagnostics.txt').write_bytes(table(full))
    counts = 'modules=%d public=%d owners=%d mutations=%d' % (
        len(MODS),
        len(exported),
        len(names),
        len(firsts),
    )
    out.joinpath('counts.txt').write_bytes(table([counts]))
    for path in sorted(out.iterdir()):
        print(path.name + ' ' + sha(path.read_bytes()))
    print(counts)
    print('PASS audit/replay/mutations; exact-cut scope described in README.')


def main():
    validate_self()
    ap = argparse.ArgumentParser()
    ap.add_argument(
        '--archive',
        type=Path,
        default=Path(__file__).resolve().with_name(ARCH),
    )
    ap.add_argument('--evidence', type=Path)
    ap.add_argument('--worker', type=Path, help=argparse.SUPPRESS)
    a = ap.parse_args()
    archive = a.archive.resolve()
    if a.worker:
        worker(archive, a.worker)
        return
    with tempfile.TemporaryDirectory(prefix='kalai_') as tmp:
        top = Path(tmp)
        results = []
        script_path = str(Path(__file__).resolve())
        for tag, opt in [('normal', []), ('optimized', ['-O'])]:
            d = top.joinpath(tag)
            d.mkdir()
            args = [
                sys.executable,
                '-B',
                '-S',
            ] + opt + [script_path, '--archive', str(archive), '--worker', str(d)]
            results.append(run(args, top, os.environ.copy()))
        req(results[0] == results[1], 'dual-mode stdout differs')
        left = top.joinpath('normal', 'evidence')
        right = top.joinpath('optimized', 'evidence')
        left_names = sorted(p.name for p in left.iterdir())
        right_names = sorted(p.name for p in right.iterdir())
        req(left_names == right_names, 'different evidence inventories')
        for p in left.iterdir():
            req(
                p.read_bytes() == right.joinpath(p.name).read_bytes(),
                'dual-mode evidence differs: ' + p.name,
            )
        if a.evidence:
            a.evidence.mkdir(parents=True, exist_ok=False)
            for tag, result in zip(['normal', 'optimized'], results):
                shutil.copytree(top.joinpath(tag, 'evidence'), a.evidence.joinpath(tag))
                a.evidence.joinpath(tag, 'stdout.txt').write_bytes(result)
        sys.stdout.write(results[0].decode())
        print('dual-mode stdout ' + sha(results[0]))
        print('dual-mode byte equality; CR=0; stderr=0')


if __name__ == '__main__':
    main()
