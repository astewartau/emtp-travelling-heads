#!/usr/bin/env python3
"""conv_labels.py (LABELS=1 plain labels) with the toolbox set (6 pipelines) as a fourth group beside
top 10 %, top 25 % and all. make() is repo-v12's fig_pipeline_conversion_good.make, copied here with: the toolbox
group added (data from toolbox/conversion-current, made by toolbox/conversion_toolbox_current.py on the same code
path and data as conversion-v11set); the top-10 % scanner/rescan lines drawn over the first three groups only and
the toolbox set's own scanner/rescan levels drawn over the toolbox group. Writes FIGS_OUT/pipeline_conversion_good.png."""
import json, os, sys, shutil, tempfile
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch
HERE = Path(__file__).resolve().parent
MYOUT = Path(os.environ['FIGS_OUT'])
sys.path[:0] = [str(HERE / 'repo-v12/analysis'), str(HERE / 'repo-v12/figures/src')]
import followup_plots
from followup_plots import GREY, INK, INK2, PURPLE, boxes
assert os.environ.get('LABELS') == '1'
RES = HERE / 'toolbox/conversion-current'
SETS = {'good_top10': 'Top 10 %', 'good_top25': 'Top 25 %', 'all': 'All', 'toolbox6': 'Toolbox'}
CONV = {'none': 'no conversion', 'in_sample': 'one scale per pipeline, fitted on all scans',
        'from_reference_bridge': 'one scale per pipeline, fitted on the reference-site\nbridge only (applied to the other scans)'}
COLORS = {CONV['none']: GREY, CONV['in_sample']: '#b3a9dc', CONV['from_reference_bridge']: PURPLE}
STEP, GAP = 0.62, 0.5            # followup_plots.boxes spacing
GW = 3 * STEP + GAP              # one group of three boxes + gap
NPAD = 3                         # empty groups (each adds GAP) before the toolbox group


def level_lines(ax, lv, x0, x1, label_x, ha, xoff):
    for key, lab, ls, va in (('scanner_sd_ppb', 'scanner', '--', 'bottom'), ('rescan_sd_ppb', 'rescan (floor)', ':', 'top')):
        ax.plot([x0, x1], [lv[key]] * 2, color=INK2, lw=1, ls=ls)
        ax.annotate(f'{lab} {lv[key]:g}', (label_x, lv[key]), xytext=(xoff, 0), textcoords='offset points',
                    ha=ha, va=va, fontsize=8, color=INK2, annotation_clip=False)


def make():
    sd = pd.read_csv(RES / 'pipeline_conversion_good_sd.csv')
    pp = pd.read_csv(RES / 'pipeline_conversion_good_per_pipeline.csv.gz')
    summ = json.loads((RES / 'followup.json').read_text())['issue_6_pipeline_conversion_good']
    fig, axs = plt.subplots(2, 2, figsize=(18, 8.4), sharey='row')
    for j, region in enumerate(['Caudate', 'Pallidum']):
        for i, (d, col, ylab, what) in enumerate([
                (sd, 'pipeline_sd_ppb', 'SD across pipelines (ppb)', 'one value per scan condition'),
                (pp, 'rms_from_consensus_ppb', 'distance from consensus (ppb, RMS)', 'one value per pipeline')]):
            ax = axs[i, j]
            groups = {}
            for s, lab in SETS.items():
                n = summ[s]['n_pipelines']
                groups[f'{lab}\n({n} pipelines)'] = {
                    CONV[c]: d[(d.pipelines == s) & (d.region == region) & (d.conversion == c)][col].values for c in CONV}
                if s == 'all':   # empty groups: room for the top-10 % level labels before the toolbox group
                    groups.update({' ' * (k + 1): {} for k in range(NPAD)})
            boxes(groups, ylab, ax=ax, colors=COLORS, faint=set(), legend=False, fmt='{:.0f}',
                  ylim=(0, 49), cap=45, title=f'{region}: {what}')
            ax.set_xticks([t for t, l in zip(ax.get_xticks(), ax.get_xticklabels()) if l.get_text().strip()])
            ax.set_xticklabels([g for g in groups if g.strip()])
            xl = ax.get_xlim()
            split = 3 * GW + NPAD * GAP - GAP / 2 - STEP / 2   # just before the toolbox group
            ax.axvline(split, color='#e4e3df', lw=1)
            level_lines(ax, summ['good_top10'][region], xl[0], split, split, 'right', -3)
            level_lines(ax, summ['toolbox6'][region], split, xl[1], xl[1], 'left', 5)
            ax.set_xlim(xl)
            ax.title.set_y(1.06)
            ax._left_title.set_fontweight('bold')
    fig.legend(handles=[Patch(facecolor=c, edgecolor=c, alpha=0.5, label=l) for l, c in COLORS.items()], frameon=False,
               fontsize=9, loc='lower center', ncol=3, bbox_to_anchor=(0.5, 0.005))
    fig.suptitle('Pipeline conversion: one scale per pipeline, good pipelines, all and the toolbox pipelines',
                 x=0.06, ha='left', fontsize=12, color=INK)
    fig.text(0.06, -0.03, 'Good pipelines = top fraction by simulation XSIM. Toolbox = the original toolboxes\' own 6 pipelines '
             '(its consensus is a median of 6). Consensus = median over the set\'s pipelines; scale and offset a, b per pipeline '
             'fitted against it.\nEvaluated on all scans except the reference bridge (site 1 Achieva). Scan condition = subject, '
             'scanner and protocol (runs averaged). Scanner and rescan levels: SD of the same region for the top 10 % pipelines\n'
             '(left three groups) and for the 6 toolbox pipelines (right group). Box 25–75 %, whiskers 5–95 %, median printed.',
             fontsize=8.5, color=INK2, va='top')
    fig.subplots_adjust(hspace=0.42, wspace=0.22)
    return fig


tmp = Path(tempfile.mkdtemp()); followup_plots.OUT = tmp
followup_plots.save(make(), 'pipeline_conversion_good')
shutil.copy(tmp / 'pipeline_conversion_good.png', MYOUT / 'pipeline_conversion_good.png')
print('done')
