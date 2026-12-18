#!/usr/bin/env python3
"""#6 conversion figure exactly as figs_snapshot.py makes it, with plain labels when LABELS=1
(copies the last section of figs_snapshot.py; repo-v12 originals are patched in memory only). Writes to FIGS_OUT."""
import os, sys, shutil, tempfile
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
HERE = Path(__file__).resolve().parent
MYOUT = Path(os.environ['FIGS_OUT'])
sys.path[:0] = [str(HERE / 'repo-v12/analysis'), str(HERE / 'repo-v12/figures/src')]
import followup_plots
import fig_pipeline_conversion_good as F
if os.environ.get('LABELS') == '1':
    old = dict(F.CONV)
    F.CONV = {'none': 'no conversion', 'in_sample': 'one scale per pipeline, fitted on all scans',
              'from_reference_bridge': 'one scale per pipeline, fitted on the reference-site\nbridge only (applied to the other scans)'}
    F.COLORS = {F.CONV['none']: F.GREY, F.CONV['in_sample']: '#b3a9dc', F.CONV['from_reference_bridge']: F.PURPLE}
tmp = Path(tempfile.mkdtemp())
F.RES = HERE / 'conversion-v11set'; followup_plots.OUT = tmp
followup_plots.DATA_LABEL = ''
fig = F.make()
for ax in fig.axes:
    ax._left_title.set_fontweight('bold')   # as in the deck figure
for t in fig.texts:
    s = t.get_text().replace(', v12.2 data', '').replace(' v12.2 data', '')
    if os.environ.get('LABELS') == '1':
        s = s.replace('one factor per pipeline', 'one scale per pipeline')
        s = s.replace(' (#6)', '')   # no issue numbers on the meeting figures
        s = s.replace("factor a, b per pipeline fitted on regional χ against it.",
                      "scale and offset a, b per pipeline fitted against it.")
    t.set_text(s)
F.save(fig, 'pipeline_conversion_good')
shutil.copy(next(tmp.glob('pipeline_conversion_good.png')), MYOUT / "pipeline_conversion_good.png")
print('done')
