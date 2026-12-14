---
goal: 'EMTP meeting XXI (30 Nov US / 1 Dec AEST) actions before the regroup (~8am Tue 15 Dec AEST): (1) MPM details on the Site 2 protocol figure; (2)+(3) single-echo and anisotropic simulation summary for Simon and Ferdinand'
status: active
updated: 2026-12-14
kind: consequential
inputs: deck figure protocol_overview.png (~/onedrive/research/projects/travelling-heads/2026-11-30-meeting/figures/), made by $EMTP_WORK/2026-10-27-v12/meeting-figs/goodalgo/povw/po_bip.py via run_bip.py; $EMTP_WORK/2026-12-01-simprot-pilot/ (pilot + campaign-fix); handovers 2026-12-01-emtp-simulated-protocols-plan.md §8–9 and 2026-12-03-emtp-romeo-single-echo.md
code: protocol_overview_mpm.py, v3_fixed.py (run with $EMTP_WORK/2026-10-27-v12/meeting-figs/venv/bin/python); extract_mpm_bunya.sh (for Ashley to run on Bunya)
outputs: summary.md (email text for actions 2–3, drafted in Outlook 14 Dec); v3_fixed.md (V3 single-echo check redone with the 6 Dec mask fix); mpm_params.csv (filled 14 Dec from s002001 Prisma sidecars on RDM Q0748); protocol_overview_mpm.png (copied to the 30 Nov deck figures folder)
owner: work account
privacy: private-emtp (site numbers only)
backup: ~/onedrive/research/projects/travelling-heads/2026-11-30-meeting/figures/
---
# 2026-12-14-meeting-xxi-actions


MPM figure (action 1): the MPM parameters are not on the VM. The October decisions note says the site2-prisma session has a `local2_mpm` folder that was left out as not-QSM; the raw data is on Bunya under $EMTP_SCRATCH/projects/emtp (raw tree `full/<raw-drop>/`). Steps: run extract_mpm_bunya.sh on Bunya, copy mpm_params.template.csv to mpm_params.csv and fill it, then `$EMTP_WORK/2026-10-27-v12/meeting-figs/venv/bin/python protocol_overview_mpm.py`. The script was tested with dummy values; it refuses to draw while values are missing. The MT pulse settings (offset, angle, duration) are usually not in dcm2niix sidecars and may need the site's protocol printout.
