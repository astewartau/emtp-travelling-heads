# ROMEO t0 / t05 / indiv fields -> HARPERELLA variants (+ V-SHARP control) ->
# iLSQR / STAR, campaign wrappers via pipeline.run_algo (v12.2 SIFs), composed as the campaign does.
# Keeps local fields in node-local $TMPDIR for voxana.py. Usage: chainA.py ACQ WORKDIR
import json, os, shutil, subprocess, sys
from pathlib import Path
import numpy as np, nibabel as nib
RUN = Path("$EMTP_SCRATCH/"); E = Path(__file__).resolve().parent
OLD = Path("$EMTP_SCRATCH/2026-11-25-qsmnet-romeo")
sys.path[:0] = [str(RUN / "scripts"), str(OLD)]
os.chdir(RUN)
import pipeline as P, repro_campaign as RC, rois as R
acq, W = sys.argv[1], Path(sys.argv[2])
algos = {a["slug"]: a for a in RC.derive(P.discover_algorithms("repro", acq), RC.load(RUN / "scripts/repro_campaign.yml"), "all")}
BFR = ["vsharp-qsmrs", "harperella-qsmrs", "harperella-qsmrs.sti", "harperella-qsmrs.erode3", "iharperella-qsmrs.wholerim"]
DIP = ["ilsqr-qsmrs", "star-qsmrs"]
# dipoles: pilot rows (2026-11-25) already hold vsharp and harperella.sti at all 3 modes
DIP_FOR = {"harperella-qsmrs": ["t0", "t05", "indiv"], "iharperella-qsmrs.wholerim": ["t0", "t05", "indiv"],
           "harperella-qsmrs.erode3": ["t05", "indiv"]}
MODES = {"t0": {"temporal_uncertain_unwrapping": 0}, "t05": {"temporal_uncertain_unwrapping": 0.5},
         "indiv": {"individual_unwrapping": True, "correct_global": True}}
IN = RUN / "data/harmonization" / acq / "inputs"
def vmask(field, mask, out):
    v = nib.load(str(field)); m = (np.abs(v.get_fdata()) > 0) & (nib.load(str(mask)).get_fdata() > 0.5)
    if not m.any(): m = nib.load(str(mask)).get_fdata() > 0.5
    nib.save(nib.Nifti1Image(m.astype(np.uint8), v.affine), str(out))
rows = []; (W / "tf").mkdir(parents=True, exist_ok=True); (W / "lf").mkdir(exist_ok=True)
for mode, cfg in MODES.items():
    fi, fo = W / mode / "fm_in", W / mode / "fm_out"; fi.mkdir(parents=True); fo.mkdir(parents=True)
    for f in ("phase.nii.gz", "magnitude.nii.gz", "mask.nii.gz", "params.json"): shutil.copy2(IN / f, fi / f)
    (fi / "config.json").write_text(json.dumps(cfg))
    r = subprocess.run(["bash", str(OLD / "romeo-x/run.sh"), str(fi), str(fo)], capture_output=True, text=True,
                       env={**os.environ, "PATH": f"{OLD}/bin:" + os.environ["PATH"]})
    if r.returncode: print("FAIL fm", acq, mode, r.stderr[-500:]); continue
    tf = fo / "totalfield.nii.gz"; shutil.copy2(tf, W / "tf" / f"{mode}.nii.gz")
    for b in BFR:
        bi, bo = W / mode / f"{b}_in", W / mode / f"{b}_out"; bi.mkdir(parents=True)
        shutil.copy2(tf, bi / "totalfield.nii.gz"); shutil.copy2(IN / "params.json", bi / "params.json"); vmask(tf, IN / "mask.nii.gz", bi / "mask.nii.gz")
        try: P.run_algo(algos[b], bi, bo, "apptainer")
        except Exception as e: print("FAIL bfr", acq, mode, b, e); continue
        lf = bo / "localfield.nii.gz"
        if not lf.exists(): print("FAIL bfr (no output)", acq, mode, b); continue
        shutil.copy2(lf, W / "lf" / f"{mode}_{b}.nii.gz")
        if mode not in DIP_FOR.get(b, []): continue
        for d in DIP:
            di, do = W / mode / f"{b}_{d}_in", W / mode / f"{b}_{d}_out"; di.mkdir(parents=True)
            shutil.copy2(lf, di / "localfield.nii.gz"); shutil.copy2(IN / "params.json", di / "params.json"); vmask(lf, bi / "mask.nii.gz", di / "mask.nii.gz")
            try: P.run_algo(algos[d], di, do, "apptainer")
            except Exception as e: print("FAIL dip", acq, mode, b, d, e); continue
            c = do / "chimap.nii.gz"
            if not c.exists(): print("FAIL dip (no output)", acq, mode, b, d); continue
            rows.append({"mode": mode, "pipeline": f"romeo-qsmrs+{b}+{d}", "acq": acq, **R.rois(c, acq)})
    shutil.rmtree(W / mode, ignore_errors=True)
(E / "rows" / f"{acq}.json").write_text(json.dumps(rows)); print("rows", acq, len(rows))
