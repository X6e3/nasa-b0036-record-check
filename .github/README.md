# NASA PCoE battery data: a change in B0036's recorded temperature and two shared pre-load voltage anomalies

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24892543.svg)](https://doi.org/10.5281/zenodo.24892543)

A short note and a check script on the raw records of cells B0036, B0033 and B0034 of the NASA PCoE
Battery Data Set (B. Saha and K. Goebel, 2007), a common benchmark for battery health and lifetime methods.

![Figure 1 of the note: temperature rise per discharge, B0036 discharges 21 and 22, voltage before load, peak-time difference](../results/b0036_check.png)

## What the records show

1. **A change in the recorded temperature of B0036 after discharge 21.** The temperature rise during each 2 A
   discharge is 1.25 to 2.16 °C in discharges 1 to 21 and 10.92 to 13.10 °C in discharges 22 to 197. In
   discharges 2 to 21 the temperature peaks in the first half of the discharge, near the time the temperature
   of the 4 A cell B0034 peaks, and falls while the load continues. B0033 and B0034, recorded on the same
   clock, show no such change.
2. **Two pre-load voltage anomalies shared by all three cells.** In B0033, B0034 and B0036 the two highest
   voltages before load belong to discharges 46 and 114 (4.27 to 4.52 V; the next highest is 4.202 V or
   lower). Each follows one of the two shortest charge records, the only charge records that contain NaN.

The records do not show the causes.

## If you use these cells

- For any analysis that uses temperature, treat B0036 discharges 1 to 21 and the charge records before
  discharge 22 separately, or leave them out.
- Treat discharges 46 and 114 and the charges `cycle(112)` and `cycle(278)` separately in all three cells,
  for capacity as well as for voltage and temperature.
- State which index you use: `cycle(k)` (MATLAB index over all record types) or the discharge number.

[`results/b0036_flags.csv`](../results/b0036_flags.csv) lists the 54 records named above.

## Contents

- [`note/b0036-note.pdf`](../note/b0036-note.pdf): the note, 4 pages.
- [`scripts/check_b0036.py`](../scripts/check_b0036.py): reads the four .mat files, runs 23 checks (4 of them
  confirm the SHA-256 of the input files) and recomputes every value in the note; numpy and scipy only, no model
  fitted.
- [`results/`](../results): per-discharge tables, the flag list, the figure, `summary.json` and the printed output.
- [`README.md`](../README.md): data source, input checksums, definitions and the list of checks.

The files outside `.github/`, `note/` and `CITATION.cff` are the archived package, byte for byte
(`SHA256SUMS.txt`). If you find a mistake, please open an issue.

## Cite

Koç, C. (2026). NASA PCoE battery data: a change in B0036's recorded temperature and two shared pre-load voltage
anomalies. Zenodo. https://doi.org/10.5281/zenodo.24892543

## License

The script is released under the Apache License 2.0 (`LICENSE`); the note, the figure, the outputs and this text
under CC BY 4.0. The input data belong to the NASA Prognostics Data Repository.
