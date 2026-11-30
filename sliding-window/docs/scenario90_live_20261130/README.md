# Live 90% window scenario

The analysis note preserves pages 1-68 and replaces the following 90% window scenario on every refresh. The checked-in PDF is a dated snapshot; CERNBox hosts the live PDF.

The remote deployment is scan_261106/scenario90_refresh_20261130 on lxplus. `scenario90_dashboard_20261130.py` runs from scan_261106; `update_doc.py` runs from its refresh directory with the immutable 68-page baseline (`base68.pdf`) and pypdf in `lib`. Dependencies: CMSSW ROOT environment, numpy, matplotlib, pypdf 5.9.

The refresh job regenerates partial limits, aggregates the two 90% toy ensembles, updates charts and replaces the PDF atomically, then waits 600 seconds. Snapshot times and returned/valid/planned counts are explicit. No missing result is imputed. This is a publisher, not a guarantee that failed physics jobs have recovered or that fit results are validated.

Publisher cluster: 14104715. Main validation: 14101083. SM-tail stress test: 14101341. Workspace/limit recovery: 14101082.

Live PDF: https://cernbox.cern.ch/files/spaces/eos/user/s/soffi/www/Xee/261106/Xee_analysis_note.pdf

90% dashboard: https://cernbox.cern.ch/files/spaces/eos/user/s/soffi/www/Xee/261106/scan_SR_CR/scenario90_dashboard_20261130/index.html
