# deck-figs-fix

Goal: simulated-protocols deck figures redrawn after the QSM-CI `_valid_mask` fix (simse17 ROMEO rerun, 6 Dec 2026).
Inputs: ../campaign-fix/per_pipeline.csv (flag column cleared: flag lifted) and ../campaign-fix/sim_rois_fix.csv, via camp/.
Code: simfigs.py = ../deck-figs/simfigs.py minus the "flagged" legend entry. Run: $EMTP_WORK/2026-10-27-v12/meeting-figs/venv/bin/python -I simfigs.py camp .
Changed vs deck-figs: fig1 (single echo 7.4 → 5.1 %, bridge better 87 → 69 %), fig4 (single-echo LOSO 84–93 → 61–85 %). fig2, fig3 identical in numbers.
Updated: 2026-12-06
Privacy: private-emtp
