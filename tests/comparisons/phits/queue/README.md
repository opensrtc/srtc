# PHITS qualification queue results

**PHITS-only** batch runs for the SRTC cross-check queue. See [`../phits_fwd/README.md`](../phits_fwd/README.md).

Run artifacts are **gitignored** under `runs/`; only this README is tracked.

## Headless resume (skip finished cases)

Use `RESUME_RUN` to continue an interrupted stamp. With default `SKIP_OK=1`, cases are skipped when:

- `status.txt` says `status=ok`, or
- `phits.out` contains ` END ` (finished but interrupted before status was written)

```bash
export SRTC_PHITS_BIN="$HOME"/phits/PHITS333_NEA/phits/bin/phits.sh   # your own install

# Background / nohup — logs only to run.log inside the stamp dir
nohup env HEADLESS=1 SKIP_REGEN=1 SKIP_OK=1 \
  RESUME_RUN=tests/comparisons/phits/queue/runs/20260612T210632Z \
  PHITS_JOBS=96 \
  ./tests/comparisons/phits_fwd/run_queue.sh \
  >> tests/comparisons/phits/queue/runs/20260612T210632Z/nohup.out 2>&1 &
echo $! > tests/comparisons/phits/queue/runs/20260612T210632Z/pid.txt
```

Monitor:

```bash
tail -f tests/comparisons/phits/queue/runs/20260612T210632Z/run.log
python3 tests/comparisons/phits_fwd/collect_queue_results.py tests/comparisons/phits/queue/runs/20260612T210632Z
```

Optional env:

| Variable | Effect |
|----------|--------|
| `SKIP_OK=1` | Skip successful / END-complete cases (default when `RESUME_RUN` set) |
| `SKIP_FAIL=1` | Also skip cases already marked `status=fail` (no retries) |
| `SKIP_REGEN=1` | Don't regenerate `.inp` decks (recommended on resume) |
| `SKIP_MANIFEST=1` | Run only slab_beam tiers |
| `QUEUE_TIERS=core` | Skip smoke tier |
| `HEADLESS=1` | Don't tee progress to stdout |

## Fresh run

```bash
export SRTC_PHITS_BIN="$HOME"/phits/PHITS333_NEA/phits/bin/phits.sh   # your own install
PHITS_JOBS=96 ./tests/comparisons/phits_fwd/run_queue.sh
```

SRTC comparison: `./tests/comparisons/phits_fwd/compare_from_queue.sh`
