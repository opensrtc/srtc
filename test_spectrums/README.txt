test_spectrums/
  OLTARIS 350 km x 350 km x 53 deg proton differential fluence tables [cm-2 MeV-1 day-1]
  and dose-vs-depth reference (350x350x53deg_Dose_vs_Depth.csv).

  350kmx350kmx53deg_proton_0gcm2.csv       external (unshielded) spectrum
  350kmx350kmx53deg_proton_<X>gcm2.csv     after X g/cm2 solid Al
  350x350x53deg_Dose_vs_Depth.csv          absorbed dose vs Al areal density [mGy/day]

Use in adjoint decks, e.g.:

  primary_spectrum file proton test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv per_cm2_mev false

Paths are resolved relative to the deck file, the current working directory, or parent directories.

Batch-processing input spectra (for `srtc detector-report`)
-----------------------------------------------------------
The OLTARIS CSVs above are 2-column differential tables. The `detector-report`
batch driver instead reads IRENE (AE9/AP9) differential-fluence exports via the
"Energy levels (MeV):" header. Minimal one-interval examples of that format:

  batch_example_proton.dat     proton (AP9) input spectrum
  batch_example_electron.dat   electron (AE9) input spectrum

Run both through a detector geometry with:

  srtc detector-report --config examples/detector_report/report.toml \
    --source "trapped_p:proton:test_spectrums/batch_example_proton.dat" \
    --source "trapped_e:electron:test_spectrums/batch_example_electron.dat" \
    --niel silicon --output out/detector_report/results.txt

The environment (source) region defaults to the outermost non-world region; append
:<region_id> to a --source to pin it explicitly
(e.g. "...:test_spectrums/batch_example_proton.dat:2").

Full IRENE time-series exports (many intervals) also parse — the parser takes the
last data row. See test_spectrums/350x350x53_export/*.AE9/*.AP9 for real exports.
