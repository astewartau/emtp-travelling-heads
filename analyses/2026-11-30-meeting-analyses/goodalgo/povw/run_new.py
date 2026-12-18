import sys, pathlib
sys.path.insert(0, '$EMTP_WORK/2026-10-27-v12/meeting-figs/goodalgo/repo-v12/figures/src')
sys.path.insert(0, '$EMTP_WORK/2026-10-27-v12/meeting-figs/goodalgo/repo-v12/analysis')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import followup_plots as F
F.OUT = pathlib.Path(''+__import__('os').environ['FIGS_OUT']+'')
import po_new as po
F.save(po.make(), 'protocol_overview')
