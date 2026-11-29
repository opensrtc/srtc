## Which validation gate covers this change?

<!-- Name the test. If none applies, say why — that is an acceptable answer, but
     it has to be an answer. A change to transport physics, cross sections or
     tallies needs a reference-curve band or a documented reason none exists.
     See CONTRIBUTING.md. -->

## What changed, and what was wrong before

<!-- -->

## Did a physics number move?

<!-- If yes: which, before -> after, measured how (command + histories + seed).
     If a pinned band or an #[ignore]d target needs re-measuring, say so. -->

- [ ] No physics number moved
- [ ] A number moved and the band is re-measured
- [ ] A known-gap pin got better and its `#[ignore]`d target is re-checked

## Checks

- [ ] `./scripts/ci_run_tests.sh fast`
- [ ] `./scripts/ci_run_tests.sh physics` (or: it does not reach my change)
- [ ] `cargo fmt --all` and clippy clean with `-D warnings`
- [ ] Measured against a **real** physics library, not the `data/xs_sample` seeds
- [ ] `./scripts/validation_ledger.py run` re-run and `tests/validation/ledger.json` committed (the `Validation ledger is current` check)
- [ ] Opened from a branch; merge is left to the maintainer
