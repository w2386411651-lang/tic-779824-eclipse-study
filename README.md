# TIC 779824: changing stellar eclipses

**2026-11-26 · AI-assisted archival research note · Not peer reviewed**

TIC 779824 (TGV-198) is a previously reported multiple-eclipse candidate. The original study identified a 15.9701-day pair (A) and left the second clock (B) ambiguous. Four TESS primary eclipses and two ground surveys support a B recurrence of **29.97151 days**. The A eclipses appear both **shallower and narrower** at later epochs. Between TESS sectors 34 and 88, the calibrated central light losses fell by about **25%** for the primary eclipse and **32%** for the secondary. Model-independent half-depth crossing estimates on 30-minute bins show decreases of about **21 and 37 minutes**. The B primary loss is consistent with a constant value in these same-camera data. [Original study, figure 13](https://doi.org/10.1093/mnras/stad2947) · [中文项目结果](PROJECT_RESULTS.md)

![Calibrated eclipse depths and widths for TIC 779824](figure.png)

## What can explain it?

A progressive reduction in the overlap of the apparent stellar disks, as expected when an orbit tilts away from an edge-on view, explains both observables. We tested this idea in nine eclipses across three seasons. Two uniform-disk models predicted segments of the eclipse wings omitted from each fit. Across three assumed stellar radius ratios (0.45, 0.70, 1.00), the model with a changing projected chord gave root-mean-square errors of 2.54–2.75 detector electrons/s. A fixed chord with independent brightness amplitudes for each season and eclipse type gave 3.00–3.12 electrons/s. These folds reuse the same telescope and previously estimated event windows. They are an internal comparison of specified hypotheses, not an independent measurement of precession. Stellar surface structure, changing radii, limb darkening, and more general dynamics were not fitted. No inclination, precession period, perturbing body, or bound outer orbit has been established. [Model scores](tic779824/cause_test/wing_predictions.csv) · [Individual eclipse scores](tic779824/cause_test/event_predictions.csv)

A separate timing test looked for the sinusoidal shift expected in one specific interpretation of the four B primaries: a third star eclipsing the same member of A. The phase-locked term was not detected (F-test p = 0.811, one residual degree of freedom). Its signed semiamplitude is poorly constrained: −15.9 min, with a residual-scaled 95% interval of approximately −677 to +645 min. Three of four measurements sample nearly the same part of the inner orbit. This test cannot distinguish an eclipsing triple from two eclipsing pairs. Independent same-filter ZTF images support the continued presence of an A secondary eclipse, but competing flux extraction methods give opposite signs for its historical trend. [Four-event inputs](tic779824/outer_eclipse_clock/four_events.csv) · [Ground comparison](tic779824/same_g_comparison.csv)

## Reproduction

The repository includes derived measurements, the time-binned profiles used for model comparison, the fitting code, and links to the public source products. From a local copy with Python, NumPy, SciPy and pandas installed, run:

```sh
python tic779824/cause_test/compare_shapes.py
python tic779824/outer_eclipse_clock/test_clock.py
```

The first command fits the supplied profiles and reproduces the eclipse-wing comparison. The second uses the supplied corrected event times, orbital clocks and aperture timing variants. Each rewrites its result tables locally. The missing-light measurements are electron rates recorded by TESS, not stellar luminosities. Dates in the timing files are BJD minus 2457000; `time` in the profile file is a day offset from its listed eclipse center. `flux` is the extracted electron rate after subtracting the local out-of-eclipse median. `exposure` is the combined exposure duration in days. The median subtraction has no effect on the fitted local intercept. [Depth and width changes](tic779824/calibrated_depths/changing_eclipses.csv) · [Constant-width controls](tic779824/calibrated_depths/width_null_comparison.csv) · [Source files and original product checksums](SOURCE_DATA.md)

Other archival findings are summarized separately with their evidentiary limits. Selected supporting tables are in `other_results/`. This is a public research note published under the repository account, prepared with OpenAI Codex using public astronomical observations. The observing teams are credited as data providers. This release makes no claim of publication priority or institutional endorsement.
