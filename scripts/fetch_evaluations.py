#!/usr/bin/env python3
"""Fetch raw evaluated nuclear data from the evaluators' own servers.

SRTC redistributes no evaluated nuclear data. This script gets each file from the
organisation that publishes it, checks it against the SHA-256 pinned in
data/evaluations.json, and unpacks it into the store the library build reads:

    data/reference/endf/<library>/<folder>/<folder>_<ZZZ>-<Sym>-<A>_<MAT>.zip

Libraries (--library):

    jendl-5        JENDL-5 from JAEA (default; what SRTC is validated on). JAEA's
                   server refuses scripted downloads, so the four files are
                   downloaded in a browser: this script prints the links, waits
                   for them to appear in a downloads folder, and takes it from
                   there. Gaps (49 proton evaluations JENDL-5 lacks) are filled
                   from ENDF/B-VIII.1 and TENDL-2025, downloaded automatically.
    endf-b-viii.1  ENDF/B-VIII.1 from NNDC, gaps from TENDL-2025. Fully automatic.
    tendl-2025     TENDL-2025 (protons, neutrons), electrons and photons from
                   ENDF/B-VIII.1. Fully automatic.

Only what the build reads is written: the naturally occurring isotopes
(data/reference/isotopes.csv) of the p and n sublibraries and the elemental
e and photo evaluations. A file already in the store is left as it is.

Usage:
    scripts/fetch_evaluations.py                          # JENDL-5, guided
    scripts/fetch_evaluations.py --library endf-b-viii.1
    scripts/fetch_evaluations.py --downloads ~/Downloads --downloads /media/usb
    scripts/fetch_evaluations.py --check                  # report coverage only
    scripts/fetch_evaluations.py --no-wait                # never prompt (CI)

Exit status: 0 complete, 1 error, 3 browser downloads still needed (--no-wait or
no terminal), 4 some needed nuclide has no evaluation in any library.

Maintainers: --pin-tendl downloads every TENDL-2025 file a build may need and
records its digest in data/evaluations.json.
"""
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import sys
import tarfile
import tempfile
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCES = ROOT / "data" / "evaluations.json"
ISOTOPES = ROOT / "data" / "reference" / "isotopes.csv"
FOLDERS = ("p", "n", "e", "photo")
ELEMENTAL = ("e", "photo")  # A=0 evaluations; p and n are per nuclide
USER_AGENT = "srtc-fetch-evaluations/1"
MARKER = ".fetch.json"  # which pins a library directory was fetched under
SYMBOLS = {}
ZIP_TIME = (2000, 1, 1, 0, 0, 0)  # fixed, so a rewritten zip is byte-identical


def say(msg):
    print(f"==> {msg}", flush=True)


def note(msg):
    print(f"    {msg}", flush=True)


def die(msg, code=1):
    print(f"error: {msg}", file=sys.stderr, flush=True)
    sys.exit(code)


# ---------------------------------------------------------------------------
# What the build needs
# ---------------------------------------------------------------------------
def natural_isotopes():
    """{z: (symbol, [a, ...])} of every naturally occurring nuclide."""
    out = {}
    with open(ISOTOPES, newline="") as f:
        for r in csv.DictReader(f):
            if float(r["abundance"]) <= 0.0:
                continue
            z = int(r["z"] if "z" in r else r["Z"])
            sym, a = r["symbol"], int(r["a"])
            out.setdefault(z, (sym, []))[1].append(a)
    return out


def needed_set(isotopes, elements=None, neutrons=True):
    """{(folder, z, a)} the build may look up (for `elements` only, if given;
    without the `n` sublibrary for a charged-particle library)."""
    need = set()
    for z, (_, masses) in isotopes.items():
        if elements is not None and z not in elements:
            continue
        for folder in ELEMENTAL:
            need.add((folder, z, 0))
        for folder in ("p", "n") if neutrons else ("p",):
            for a in masses:
                need.add((folder, z, a))
    return need


def material_elements(names):
    """The elements (Z) of compendium materials given by name, slug or id.
    A name may itself contain commas ("Muscle Equivalent-Liquid, without
    sucrose"): the longest comma-joined run that names a material wins."""
    comp = ROOT / "data" / "compendium"
    keys = {}
    with open(comp / "materials.csv", newline="") as f:
        for r in csv.DictReader(f):
            for k in [r["id"], r["name"], r["slug"]] + r.get("aliases", "").split(";"):
                if k.strip():
                    keys.setdefault(k.strip().lower(), r["id"])
    toks, ids, i = names.split(","), set(), 0
    while i < len(toks):
        for j in range(len(toks), i, -1):
            mid = keys.get(",".join(toks[i:j]).strip().lower())
            if mid is not None:
                ids.add(mid)
                i = j
                break
        else:
            die(f"no compendium material named {toks[i].strip()!r}", 2)
    with open(comp / "material_elements.csv", newline="") as f:
        return {int(r["z"]) for r in csv.DictReader(f) if r["material_id"] in ids}


# ---------------------------------------------------------------------------
# The store
# ---------------------------------------------------------------------------
def parse_store_name(name):
    """(z, a) from `<folder>_<zzz>-<sym>-<a>_<mat>.zip`; None for metastables."""
    if not name.endswith(".zip"):
        return None
    try:
        _, rest = name[:-4].split("_", 1)
        z, _sym, a_mat = rest.split("-", 2)
        return int(z), int(a_mat.split("_")[0])
    except ValueError:
        return None


def store_index(store, library):
    """{(folder, z, a)} present for one library."""
    have = set()
    for folder in FOLDERS:
        d = store / library / folder
        if d.is_dir():
            for entry in os.listdir(d):
                key = parse_store_name(entry)
                if key:
                    have.add((folder, *key))
    return have


def endf_identity(data):
    """(z, a, liso, mat) of an ENDF-6 file, from its MF=1 MT=451 records."""
    head = []
    for raw in data[:4096].splitlines():
        line = raw.decode("latin-1").rstrip("\r")
        if len(line) >= 75 and line[70:72].strip() == "1" and line[72:75].strip() == "451":
            head.append(line)
            if len(head) == 2:
                break
    if len(head) < 2:
        return None

    def num(field):
        s = field.strip()
        for i in range(len(s) - 1, 0, -1):  # ENDF floats drop the 'e': 2.6056+4
            if s[i] in "+-" and s[i - 1] not in "eE+-":
                s = s[:i] + "e" + s[i:]
                break
        return float(s) if s else 0.0

    za = int(round(num(head[0][0:11])))
    liso = int(round(num(head[1][33:44])))
    mat = int(head[0][66:70])
    return za // 1000, za % 1000, liso, mat


def write_store_file(dest_dir, folder, z, a, mat, symbol, data):
    stem = f"{folder}_{z:03d}-{symbol}-{a}_{mat:04d}"
    dest_dir.mkdir(parents=True, exist_ok=True)
    tmp = dest_dir / f".{stem}.zip.partial"
    info = zipfile.ZipInfo(f"{stem}.dat", date_time=ZIP_TIME)
    info.compress_type = zipfile.ZIP_DEFLATED
    info.external_attr = 0o644 << 16
    with zipfile.ZipFile(tmp, "w") as zf:
        zf.writestr(info, data)
    tmp.rename(dest_dir / f"{stem}.zip")
    return f"{stem}.zip"


class HashingReader:
    """Read-through SHA-256 of everything that passes."""

    def __init__(self, raw):
        self.raw, self.h, self.n = raw, hashlib.sha256(), 0

    def read(self, size=-1):
        b = self.raw.read(size)
        self.h.update(b)
        self.n += len(b)
        return b

    def drain(self):
        while self.read(1 << 20):
            pass


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Archives (JENDL-5 browser files, ENDF/B-VIII.1 NNDC tarballs)
# ---------------------------------------------------------------------------
def unpack_archive(path, spec, out_dir, want, member_pattern=None):
    """Stream `path`, writing into `out_dir` every member whose (z, a) is in
    `want` (a set of (z, a)), then verify the archive against its pin. Returns
    the (z, a) written. The caller stages `out_dir` and discards it if this
    dies, so a wrong file never reaches the store.

    `member_pattern` (the library's, from evaluations.json) names the main
    evaluation files. JENDL-5 updates also ship alternatives for the same
    nuclide (`_u20` cut at 20 MeV, `_0K`, `_300K`, `_act`), and without it the
    one kept would depend on member order."""
    folder = spec["folder"]
    keep = re.compile(member_pattern) if member_pattern else None
    written = set()
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
        f.seek(0)
        if "tar_sha256" in spec:  # digest of the uncompressed tar
            stream = HashingReader(gzip.GzipFile(fileobj=f) if gz else f)
            tar_in, expect = stream, spec["tar_sha256"]
        else:  # digest of the file as downloaded
            stream = HashingReader(f)
            tar_in, expect = (gzip.GzipFile(fileobj=stream) if gz else stream), spec["sha256"]
        with tarfile.open(fileobj=tar_in, mode="r|") as tf:
            for member in tf:
                if not member.isfile() or (keep and not keep.search(member.name)):
                    continue
                data = tf.extractfile(member).read()
                ident = endf_identity(data)
                if ident is None:
                    continue
                z, a, liso, mat = ident
                if liso != 0 or (z, a) not in want or (z, a) in written:
                    continue
                write_store_file(out_dir, folder, z, a, mat, SYMBOLS[z], data)
                written.add((z, a))
        if tar_in is not stream:
            tar_in.read()  # rest of the gzip member, so the file digest is whole
        stream.drain()
    got = stream.h.hexdigest()
    if got != expect:
        die(
            f"{path} does not match the version SRTC is pinned to\n"
            f"       expected sha256 {expect}\n       got             {got}\n"
            f"       If the download was interrupted, delete it and download it again. If the\n"
            f"       evaluator has published a new version, SRTC needs a new pin: please open\n"
            f"       an issue at https://github.com/opensrtc/srtc/issues"
        )
    return written


def http_get(url, dest=None, tries=3):
    last = None
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=120) as r:
                ctype = r.headers.get("Content-Type", "")
                if dest is None:
                    data = r.read()
                    if data[:200].lstrip().lower().startswith((b"<html", b"<!doctype")) or "text/html" in ctype:
                        raise RuntimeError(f"{url} returned a web page, not a data file")
                    return data
                with open(dest, "wb") as out:
                    shutil.copyfileobj(r, out, 1 << 20)
                return dest
        except urllib.error.HTTPError as e:
            if e.code == 404:
                raise
            last = e
        except (urllib.error.URLError, TimeoutError, ConnectionError, RuntimeError) as e:
            last = e
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"could not download {url}: {last}")


def terminal():
    """The user's terminal, even when stdin is not it (the installers run under
    `curl | bash` and give their children /dev/null); None without one (CI)."""
    try:
        return open("/dev/tty", "r+")
    except OSError:
        return None


def ask(prompt):
    t = terminal()
    if t is None:
        raise EOFError
    with t:
        t.write(prompt)
        t.flush()
        if not t.readline():
            raise EOFError


def find_browser_file(spec, dirs):
    names = [spec["file"]]
    if spec["file"].endswith(".gz"):
        names.append(spec["file"][:-3])  # browsers may unpack .tar.gz to .tar
    for d in dirs:
        for n in names:
            p = Path(d).expanduser() / n
            if p.is_file():
                return p
    return None


def browser_archives(lib, specs, dirs, wait):
    """{file: path} for every browser archive, prompting until all are found."""
    while True:
        found = {s["file"]: find_browser_file(s, dirs) for s in specs}
        missing = [s for s in specs if found[s["file"]] is None]
        if not missing:
            return found
        where = "\n".join(f"      {Path(d).expanduser()}" for d in dirs)
        print(
            f"\n{lib['title']} has to be downloaded in a web browser: {lib['browser_note']}\n\n"
            f"  1. Open {lib['page']}\n"
            f"  2. Download these {len(missing)} file(s) (or open each link below directly):\n"
            + "".join(f"       {s['file']:<28} {s['url']}\n" for s in missing)
            + f"  3. Leave them in one of these folders:\n{where}\n"
            f"     (a browser that saves .tar instead of .tar.gz is fine; either works. On a Mac,\n"
            f"     do not double-click them: a file expanded into a folder cannot be used.)\n"
            f"  Step by step, with every file listed: docs/DOWNLOADING_NUCLEAR_DATA.md\n",
            flush=True,
        )
        if not wait:
            print("Then run this again.", flush=True)
            sys.exit(3)
        try:
            ask("Press Enter once the downloads have finished (Ctrl-C to stop): ")
        except EOFError:
            sys.exit(3)


# ---------------------------------------------------------------------------
# TENDL-2025, one file per nuclide
# ---------------------------------------------------------------------------
def tendl_key(folder, z, a):
    return f"{folder}/{z}/{a}"


def tendl_fetch(lib, folder, z, a, sym, store):
    """`store` here is the staging directory of the tendl-2025 library."""
    pin = lib["files"].get(tendl_key(folder, z, a))
    if pin is None:
        return "unpinned"
    if pin == "absent":
        return "absent"
    data = http_get(lib["file_url"][folder].format(sym=sym, a=a))
    if hashlib.sha256(data).hexdigest() != pin["sha256"]:
        raise RuntimeError(f"TENDL-2025 {folder} {sym}-{a} does not match its pin")
    ident = endf_identity(data)
    if ident is None or ident[:3] != (z, a, 0):
        raise RuntimeError(f"TENDL-2025 {folder} {sym}-{a}: unexpected ENDF header {ident}")
    write_store_file(store / folder, folder, z, a, ident[3], sym, data)
    return "written"


def pin_tendl(sources, isotopes, jobs):
    lib = sources["libraries"]["tendl-2025"]
    keys = [(f, z, a, isotopes[z][0]) for z in sorted(isotopes) for f in ("p", "n") for a in isotopes[z][1]]
    say(f"pinning {len(keys)} TENDL-2025 files (downloads each once; nothing is kept)")

    def one(k):
        f, z, a, sym = k
        try:
            data = http_get(lib["file_url"][f].format(sym=sym, a=a))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return k, "absent"
            raise
        ident = endf_identity(data)
        if ident is None or ident[:3] != (z, a, 0):
            return k, "absent"
        return k, {"sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}

    files = {}
    with concurrent.futures.ThreadPoolExecutor(jobs) as ex:
        for i, (k, v) in enumerate(ex.map(one, keys), 1):
            files[tendl_key(*k[:3])] = v
            if i % 50 == 0:
                note(f"{i}/{len(keys)}")
    lib["files"] = dict(sorted(files.items(), key=lambda kv: tuple(int(x) if x.isdigit() else x for x in kv[0].split("/"))))
    SOURCES.write_text(json.dumps(sources, indent=2) + "\n")
    absent = sum(1 for v in files.values() if v == "absent")
    say(f"wrote {len(files)} pins ({absent} not published by TENDL) to {SOURCES.relative_to(ROOT)}")


def pins_digest(lib):
    keep = {k: lib[k] for k in ("archives", "files") if k in lib}
    return hashlib.sha256(json.dumps(keep, sort_keys=True).encode()).hexdigest()


def folder_pins(lib):
    """{folder: digest of that folder's pins}. Re-pinning is per folder, so a new
    JENDL-5 neutron update refetches the neutron sublibrary alone, not the proton,
    electron and photon ones too (whose browser downloads may long be deleted)."""
    out = {}
    for folder in FOLDERS:
        if "archives" in lib:
            pins = [a for a in lib["archives"] if a["folder"] == folder]
        else:
            pins = sorted((k, v) for k, v in lib.get("files", {}).items() if k.split("/")[0] == folder)
        if pins:
            out[folder] = hashlib.sha256(json.dumps(pins, sort_keys=True).encode()).hexdigest()
    return out


def read_marker(lib_dir):
    try:
        return json.loads((lib_dir / MARKER).read_text())
    except (OSError, ValueError):
        return None


def unpacked_folders(lib_dir, lib):
    """Folders whose archives were already unpacked whole under the CURRENT pins.
    Whatever such a folder still lacks, those archives do not hold, so asking
    for them again (a browser download, for JENDL-5) could never help."""
    m = read_marker(lib_dir)
    if not m:
        return set()
    done = set(m.get("folders", []))
    if "folder_pins" in m:
        now = folder_pins(lib)
        return {f for f in done if f in now and m["folder_pins"].get(f) == now[f]}
    return done if m.get("pins") == pins_digest(lib) else set()


def write_marker(lib_dir, lib, folders=()):
    done = sorted(unpacked_folders(lib_dir, lib) | set(folders))
    (lib_dir / MARKER).write_text(json.dumps(
        {"pins": pins_digest(lib), "folder_pins": folder_pins(lib), "folders": done,
         "written_unix": int(time.time())}) + "\n")


def refresh_if_repinned(lib_dir, lib):
    """Folders this script fetched under different pins (an evaluator update) are
    fetched again from scratch; the rest of the library is kept. A library it did
    not fetch (no marker: a store copied or mirrored by hand) is only ever added
    to, never replaced."""
    m = read_marker(lib_dir)
    if not m or m.get("pins") == pins_digest(lib):
        return
    now = folder_pins(lib)
    if "folder_pins" in m:
        old = m["folder_pins"]
        changed = {f for f in set(now) | set(old) if old.get(f) != now.get(f)}
    else:  # a marker from before per-folder pins: no way to tell, so all of it
        changed = set(FOLDERS)
    for folder in sorted(changed):
        d = lib_dir / folder
        if d.is_dir():
            say(f"{lib['title']} {folder}: the pinned files changed since it was fetched; fetching it again")
            aside = lib_dir / f".{folder}.repinned-{int(time.time())}"
            d.rename(aside)
            shutil.rmtree(aside, ignore_errors=True)
    kept = sorted(f for f in m.get("folders", []) if f not in changed)
    (lib_dir / MARKER).write_text(json.dumps(
        {"pins": pins_digest(lib), "folder_pins": now, "folders": kept,
         "written_unix": int(time.time())}) + "\n")


def commit_stage(stage, lib_dir):
    """Move staged files into the store, never over a (z, a) already there."""
    moved = 0
    for folder_stage in sorted(p for p in stage.iterdir() if p.is_dir()):
        final = lib_dir / folder_stage.name
        final.mkdir(parents=True, exist_ok=True)
        have = {parse_store_name(e) for e in os.listdir(final)}
        for f in sorted(folder_stage.iterdir()):
            key = parse_store_name(f.name)
            if key and key not in have:
                f.rename(final / f.name)
                have.add(key)
                moved += 1
    return moved


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--library", default="jendl-5", help="jendl-5 (default), endf-b-viii.1 or tendl-2025")
    ap.add_argument("--store", default=os.environ.get("SRTC_REFERENCE_DIR", str(ROOT / "data" / "reference")) + "/endf")
    ap.add_argument("--downloads", action="append", help="folder holding browser downloads (repeatable; default ~/Downloads)")
    ap.add_argument("--no-wait", action="store_true", help="never prompt; exit 3 if browser downloads are missing")
    ap.add_argument("--check", action="store_true", help="report what the store covers and change nothing")
    ap.add_argument("--materials", help="only require what these compendium materials need (names, slugs or ids, "
                    "comma separated); an archive that has to be unpacked anyway is unpacked whole")
    ap.add_argument("--charged-only", action="store_true",
                    help="skip the neutron sublibrary (a charged-particle library; see fetch_physics_data.sh)")
    ap.add_argument("--keep-downloads", action="store_true", help="keep the automatic downloads under <store>/.downloads")
    ap.add_argument("--jobs", type=int, default=6, help="parallel per-file downloads (TENDL)")
    ap.add_argument("--pin-tendl", action="store_true", help=argparse.SUPPRESS)
    args = ap.parse_args()

    sources = json.loads(SOURCES.read_text())
    libs = sources["libraries"]
    isotopes = natural_isotopes()
    symbols = {z: s for z, (s, _) in isotopes.items()}
    SYMBOLS.update(symbols)
    if args.pin_tendl:
        return pin_tendl(sources, isotopes, args.jobs)
    if args.library not in libs:
        die(f"unknown library {args.library!r}; choose one of {', '.join(libs)}", 2)
    primary = libs[args.library]
    order = primary["search_order"]
    store = Path(args.store).expanduser()
    neutrons = not args.charged_only
    need_all = needed_set(isotopes, neutrons=neutrons)
    need = needed_set(isotopes, material_elements(args.materials), neutrons) if args.materials else need_all
    dirs = args.downloads or [os.environ.get("SRTC_DOWNLOADS", "~/Downloads")]
    tty = terminal()
    wait = not args.no_wait and tty is not None
    if tty:
        tty.close()

    def report():
        covered, by_lib = set(), {}
        for name in order:
            have = store_index(store, name) & need
            by_lib[name] = len(have - covered)
            covered |= have
        missing = sorted(need - covered)
        say(f"{primary['title']} store at {store}: {len(need) - len(missing)} of {len(need)} needed evaluations present")
        for name in order:
            note(f"{libs[name]['title']:<14} supplies {by_lib[name]}")
        return missing

    if args.check:
        missing = report()
        for f, z, a in missing[:40]:
            note(f"missing {f} {symbols[z]}-{a}")
        sys.exit(0 if not missing else 4)

    store.mkdir(parents=True, exist_ok=True)
    dl_dir = store / ".downloads"
    for name in order:
        refresh_if_repinned(store / name, libs[name])
    # The whole store first: a nuclide the primary library lacks but a later one
    # already supplies is not a reason to fetch the primary library again.
    covered = set()
    for name in order:
        covered |= store_index(store, name) & need_all
    complete = not (need - covered)
    covered = set()
    for name in ([] if complete else order):
        lib = libs[name]
        lib_dir = store / name
        lib_dir.mkdir(parents=True, exist_ok=True)
        covered |= store_index(store, name) & need_all
        if not (need - covered):
            continue
        # Archives are unpacked whole (every natural isotope, so adding a material
        # later never needs them again); per-file sources fetch only what is asked.
        want = (need_all if "archives" in lib else need) - covered
        folders = {f for f, _, _ in (need - covered)}
        if "archives" in lib:
            folders -= unpacked_folders(lib_dir, lib)
        stage = Path(tempfile.mkdtemp(prefix=".staging-", dir=lib_dir))
        try:
            if "archives" in lib:
                specs = [s for s in lib["archives"] if s["folder"] in folders]
                if not specs:
                    continue
                if lib["download"] == "browser":
                    paths = browser_archives(lib, specs, dirs, wait)
                else:
                    dl_dir.mkdir(exist_ok=True)
                    paths = {}
                    for s in specs:
                        dest = dl_dir / s["file"]
                        if not (dest.is_file() and dest.stat().st_size == s["bytes"]):
                            say(f"downloading {lib['title']} {s['folder']} ({s['bytes'] / 1e6:.0f} MB) from {s['url']}")
                            http_get(s["url"], dest)
                        paths[s["file"]] = dest
                # Newest first: an update replaces the base release's file for
                # the nuclides it carries, and older archives fill in the rest.
                for folder in FOLDERS:
                    fspecs = sorted((s for s in specs if s["folder"] == folder), key=lambda s: -s.get("update", 0))
                    left = {(z, a) for f, z, a in want if f == folder}
                    for s in fspecs:
                        if not left:
                            break
                        say(f"unpacking {lib['title']} {folder} from {paths[s['file']]}")
                        got = unpack_archive(paths[s["file"]], s, stage / folder, left, lib.get("member_pattern"))
                        left -= got
                        note(f"{len(got)} evaluation(s)")
                if lib["download"] != "browser" and not args.keep_downloads:
                    for p in paths.values():
                        p.unlink(missing_ok=True)
            else:  # per-file (TENDL)
                todo = sorted(k for k in want if k[0] in lib["file_url"])
                if todo:
                    say(f"downloading {len(todo)} {lib['title']} evaluation(s) from {lib['page'].rsplit('/', 1)[0]}/")
                    results = {}
                    with concurrent.futures.ThreadPoolExecutor(args.jobs) as ex:
                        futs = {ex.submit(tendl_fetch, lib, f, z, a, symbols[z], stage): (f, z, a) for f, z, a in todo}
                        for fut in concurrent.futures.as_completed(futs):
                            results[futs[fut]] = fut.result()
                    n = sum(1 for v in results.values() if v == "written")
                    unpinned = sorted(k for k, v in results.items() if v == "unpinned")
                    note(f"{n} written" + (f"; {len(unpinned)} have no pin (run --pin-tendl)" if unpinned else ""))
            moved = commit_stage(stage, lib_dir)
            if moved:
                note(f"{moved} evaluation(s) added to {lib_dir}")
            write_marker(lib_dir, lib, {s["folder"] for s in specs} if "archives" in lib else ())
        finally:
            shutil.rmtree(stage, ignore_errors=True)
        covered |= store_index(store, name) & need_all
    if dl_dir.is_dir() and not any(dl_dir.iterdir()):
        dl_dir.rmdir()
    write_sources_note(store, order, libs)
    missing = report()
    if missing:
        print(
            f"warning: {len(missing)} needed evaluation(s) are in no library; a material containing\n"
            f"         one of these isotopes is built from the rest of its element (renormalized):",
            file=sys.stderr,
        )
        print("         " + ", ".join(f"{f}:{symbols[z]}-{a}" for f, z, a in missing[:30]) + (" ..." if len(missing) > 30 else ""), file=sys.stderr)
    say("done")


def write_sources_note(store, order, libs):
    """SOURCES.md beside the evaluations: where each library came from and how to cite it."""
    lines = [
        "# Where these evaluated nuclear data files came from\n",
        "Fetched by `scripts/fetch_evaluations.py` from each evaluator's own server and",
        "checked against the SHA-256 digests in `data/evaluations.json`. SRTC does not",
        "redistribute them. The zip wrapper and file name are SRTC's; the ENDF-6 text inside",
        "is the evaluator's, unmodified.\n",
    ]
    for name in order:
        lib = libs[name]
        if not (store / name).is_dir():
            continue
        lines += [f"## {lib['title']}\n", f"- Source: {lib['evaluator']}", f"- Page: {lib['page']}",
                  f"- Terms: {lib['terms']}", f"- Cite: {lib['citation']}\n"]
    (store / "SOURCES.md").write_text("\n".join(lines))


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit(130)
