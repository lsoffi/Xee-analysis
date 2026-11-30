# SR-only result snapshot, 30 November 2026

The analysis note retains the first 46 historical pages and adds a 20-page update on the SR-only candidate, latest saved toy results, inclusive distributions and operational recovery. Results are a dated snapshot, not a claim that every study has completed.

Rebuild with Python plus pypdf and reportlab:

```sh
python update_note.py ../Xee_analysis_note.pdf
```

The generator reads only the first 46 pages of its input, preventing duplicate appendices on regeneration. Review the generated PDF before replacing the canonical note.

`summary.json` records accepted, invalid and missing toys for each mass/generator/injection. It matches the saved results before the new recovery clusters 14094167/14094168. The nominal 90% SR-only limit scan is cluster 14094834; its results are not in the 95% figures.

The chosen figure of merit is median expected sensitivity subject to validation. Observed-limit agreement is not used for model selection. Nominal SM-tail generation is a stress test, not a full uncertainty-variation study.
