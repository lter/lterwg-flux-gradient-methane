# Read N evenly spaced byte slices from a 9-min GF file; keep the columns needed for filtering + CCC.
import sys, os, io, csv, numpy as np, pandas as pd
site, app, nsl, slmb = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
f = f"{os.environ['HOME']}/mnt/FluxGradient/NEON_GradientFlux_EDI_2021_2026/{site}/{site}_{app}_9min.df.final.csv"
out = f"{os.environ['HOME']}/work/ex/{site}_{app}.csv"
if os.path.exists(out): print("exists", out); sys.exit()
keep = ["gas","dLevelsAminusB","TowerPosition_A","TowerPosition_B","dConc","dConc_sd","vari_A","vari_B","numSamp_A","numSamp_B",
        "dConc.tracer","dConc.tracer_sd","tracer","ustar_interp","ustar_threshold","FG_mean","FC_turb_interp","FH2O_interp","timeEndA.local"]
sz = os.path.getsize(f); L = int(slmb*1e6)
with open(f, 'rb') as fh:
    hdr = next(csv.reader([fh.readline().decode()]))
    parts = []
    for i in range(nsl):
        fh.seek(int(sz*(i+0.5)/nsl) - L//2); b = fh.read(L)
        b = b[b.index(b'\n')+1 : b.rindex(b'\n')+1]
        parts.append(b)
d = pd.read_csv(io.BytesIO(b''.join(parts)), header=None, names=hdr, low_memory=False, usecols=[k for k in keep if k in hdr])
d['EC_mean']=np.where(d.gas=='CO2',d.FC_turb_interp,np.where(d.gas=='H2O',d.FH2O_interp,np.nan))
d.to_csv(out, index=False); print(site, app, len(d), d.gas.value_counts().to_dict())
