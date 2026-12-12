# Downloading the nuclear data (JENDL-5)

**Most users never need this page.** The installers download a prebuilt
charged-particle library, and nothing on this page is needed for it. You need this
page to **build** a library yourself:
- **neutron transport** (the full library, `--neutrons`);
- **adding a material** the prebuilt library lacks (`srtc data add-material`, list A
  below);
- the charged-particle library **built rather than downloaded** (`--from-source`);
- **developing SRTC**: download both lists and see [DEVELOPING.md](DEVELOPING.md).

A library is built from **JENDL-5**, the evaluated nuclear data library published by
the Japan Atomic Energy Agency (JAEA). SRTC does not re-host the raw JENDL-5 files, and
JAEA's server refuses downloads by scripts, so **you download a few files in your web
browser** and the build does everything else. This page lists exactly which files, for
macOS and Linux alike.

You do this once. The files are checked against SHA-256 digests pinned in SRTC
(`data/evaluations.json`), unpacked into `data/reference/endf/`, and then no longer needed.

## 1. Pick the kind of library

| | Charged-particle library (the prebuilt one, or `--from-source`) | Full library (`--neutrons`) |
|---|---|---|
| What it transports | protons, electrons, photons, light ions | the same, plus neutrons |
| What it leaves out | the dose of neutrons made by proton reactions (0.01% of trapped-proton dose behind 1 g/cm² Al, 0.3% behind 10, 3.6% behind 50); neutron sources are refused | nothing |
| Files to download | **4** (list A); none for the prebuilt one | **11** (lists A and B) |
| Use it for | total ionising dose and electronics behind typical spacecraft shielding | neutron environments (albedo neutrons, RTGs), thick or hydrogen-rich shielding, habitats, neutron SEE / displacement damage |

You can start with the charged-particle library and add neutrons later
(`./scripts/fetch_physics_data.sh --neutrons`, after downloading list B).

## 2. Download the files

Open JAEA's JENDL-5 page, <https://wwwndc.jaea.go.jp/jendl/j5/j5.html>, and download each
file below. The links go straight to JAEA's server; if one does not start a download, find
the same file name on that page. Sizes are unpacked; the downloads are smaller.

**List A — always needed (charged-particle library)**

| File | Contents | Size |
|---|---|---|
| [`jendl5-p_upd13_all.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-p_upd13_all.tar.gz) | proton sublibrary (complete, update 13) | 3.8 GB |
| [`jendl5-p_upd18.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-p_upd18.tar.gz) | proton update 18 (C-13, O-18) | 17 MB |
| [`jendl5-ea_upd4.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-ea_upd4.tar.gz) | electro-atomic sublibrary (update 4) | 27 MB |
| [`jendl5-pa.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-pa.tar.gz) | photo-atomic sublibrary | 90 MB |

**List B — only for the full library (`--neutrons`)**

| File | Contents | Size |
|---|---|---|
| [`jendl5-n.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-n.tar.gz) | neutron sublibrary (the large one: 4.4 GB to download) | 17 GB |
| [`jendl5-n_upd6.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-n_upd6.tar.gz) | neutron update 6 (N, F, Al, P) | 46 MB |
| [`jendl5-n_upd7.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-n_upd7.tar.gz) | neutron update 7 (H-2) | 1 MB |
| [`jendl5-n_upd11.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-n_upd11.tar.gz) | neutron update 11 (Ti, Cr, Mn, Fe, Co, Ni, Zn) | 1.9 GB |
| [`jendl5-n_upd12.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-n_upd12.tar.gz) | neutron update 12 | 32 MB |
| [`jendl5-n_upd14.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-n_upd14.tar.gz) | neutron update 14 (Na) | 43 MB |
| [`jendl5-n_upd17.tar.gz`](https://wwwndc.jaea.go.jp/ftpnd/ftp/JENDL/jendl5-n_upd17.tar.gz) | neutron update 17 (Fe-57) | 410 MB |

Every update listed is required: SRTC is pinned to JENDL-5 as JAEA publishes it today,
base files plus updates, applied newest first. JAEA's neutron updates 1 and 10 are not
listed because they change nothing SRTC reads (praseodymium, and metastable states); you
do not need them.

## 3. Leave them in your Downloads folder

The installer looks in `~/Downloads` (the default on macOS and on most Linux desktops).
If your browser saves somewhere else, or you copied the files from another computer, pass
the folder: `--downloads /path/to/folder` (installers, `scripts/fetch_physics_data.sh` and
`scripts/fetch_evaluations.py` all take it).

**macOS / Safari:** Safari's *Open "safe" files after downloading* setting unpacks a
`.tar.gz` into a `.tar` file. That is fine: either form works. **Do not double-click the
files**: if Archive Utility expands one into a folder, SRTC cannot use the folder; delete
it and download that file again (or turn the Safari setting off under Safari → Settings →
General).

**Linux:** browsers keep the `.tar.gz` as is. A server without a browser: download on any
other computer and copy the files over (`scp`, USB drive), then pass `--downloads`.

## 4. Run the build, or carry on

If the installer or `srtc data add-material` is waiting, press Enter. Otherwise:

```bash
./scripts/fetch_physics_data.sh                 # charged-particle library
./scripts/fetch_physics_data.sh --neutrons      # full library
```

(or the installer with `--neutrons` or `--from-source`, which runs the same script).

It checks every file's SHA-256 first. A file that does not match (an interrupted download,
or a new version JAEA has published since SRTC was pinned) is reported by name; download it
again, or, if JAEA has updated it, open an issue so SRTC can be re-pinned.

`./scripts/fetch_evaluations.py --check` (add `--charged-only` for the default library)
reports what is in place without changing anything. Once it says every needed evaluation
is present, the downloaded files can be deleted.

## Citing JENDL-5

JENDL-5 is © Japan Atomic Energy Agency. If you publish results computed with SRTC on
JENDL-5, cite: O. Iwamoto et al., "Japanese evaluated nuclear data library version 5:
JENDL-5", *J. Nucl. Sci. Technol.* 60(1), 1–60 (2023),
doi:[10.1080/00223131.2022.2141903](https://doi.org/10.1080/00223131.2022.2141903).
See [THIRD_PARTY.md](../THIRD_PARTY.md) for the terms and the evaluations SRTC takes from
ENDF/B-VIII.1 and TENDL-2025 where JENDL-5 has none (downloaded automatically).
