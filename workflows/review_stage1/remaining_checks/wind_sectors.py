import os,numpy as np,pandas as pd,rasterio
from rasterio.windows import from_bounds
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif',CURL_CA_BUNDLE=os.path.expanduser('~/.ccr/ca-bundle.crt'))
TW={'HARV':(42.53691,-72.17265),'TOOL':(68.66109,-149.37047),'UNDE':(46.23391,-89.53725)}  # NEON tower locations
rng=np.random.default_rng(3); out=[]; summ=[]
for s in ['HARV','TOOL','UNDE']:
    la,lo=TW[s]
    t=f"{int(np.floor(la/3)*3):+03d}".replace('+','N').replace('-','S')+(f"E{int(np.floor(lo/3)*3):03d}" if lo>=0 else f"W{int(-np.floor(lo/3)*3):03d}")
    f=f'/vsicurl/http://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif'
    R=1500; dl=R/111320; dn=dl/np.cos(np.radians(la))
    with rasterio.open(f) as ds:
        w=from_bounds(lo-dn,la-dl,lo+dn,la+dl,ds.transform).round_offsets().round_lengths(); a=ds.read(1,window=w); tr=ds.window_transform(w)
    rr,cc=np.mgrid[0:a.shape[0],0:a.shape[1]]; xs,ys=rasterio.transform.xy(tr,rr,cc); xs=np.array(xs).reshape(a.shape); ys=np.array(ys).reshape(a.shape)
    dx=(xs-lo)*111320*np.cos(np.radians(la)); dy=(ys-la)*111320; dist=np.hypot(dx,dy); bear=(np.degrees(np.arctan2(dx,dy))+360)%360
    wet=np.isin(a,[80,90,95])
    F=pd.read_csv(f'{s}_foot.csv'); F['t']=pd.to_datetime(F.timeBgn,utc=True).dt.tz_localize(None)
    X=pd.read_csv(f'{s}_flux.csv'); X['t']=pd.to_datetime(X.t); X=X.dropna(subset=['flux'])
    M=pd.merge_asof(X.sort_values('t'),F[['t','wd','x90']].dropna(subset=['wd']).sort_values('t'),on='t',direction='nearest',tolerance=pd.Timedelta('30min')).dropna(subset=['wd'])
    M['f']=M.flux*12.011*86400/1000          # mg C m-2 d-1
    M['sec']=(((M.wd+15)%360)//30*30).astype(int)
    for sec,x in M.groupby('sec'):
        d=np.median(x.x90.clip(upper=R)) if x.x90.notna().any() else 500
        mk=(dist<=d)&(np.abs(((bear-sec+180)%360)-180)<=15)
        wf=wet[mk].mean() if mk.any() else np.nan
        out.append(dict(SITE_ID=s,sector=sec,n=len(x),flux_mean=x.f.mean(),flux_median=x.f.median(),x90_median=d,wet_frac=wf,wet_frac_1km=wet[(dist<=1000)&(np.abs(((bear-sec+180)%360)-180)<=15)].mean()))
    O=pd.DataFrame([r for r in out if r['SITE_ID']==s])
    wetsec=O[O.wet_frac>0.05].sector.tolist()
    M['day']=M.t.dt.date
    def bm(v,dd):
        days=np.unique(dd); idx={k:np.where(dd==k)[0] for k in days}; b=[]
        for _ in range(1000):
            pick=rng.choice(days,len(days)); b.append(v[np.concatenate([idx[k] for k in pick])].mean())
        return v.mean(),*np.percentile(b,[2.5,97.5])
    a1=bm(M.f.values,M.day.values); dry=M[~M.sec.isin(wetsec)]; a2=bm(dry.f.values,dry.day.values) if len(dry)>20 else (np.nan,)*3
    from scipy.stats import spearmanr
    r=spearmanr(O.wet_frac,O.flux_mean,nan_policy='omit')
    summ.append(dict(SITE_ID=s,n_halfhours=len(M),n_days=M.day.nunique(),wet_cover_1km=wet[dist<=1000].mean(),wet_sectors=','.join(map(str,wetsec)),share_hh_from_wet_sectors=M.sec.isin(wetsec).mean(),
        mean_all=a1[0],all_lo=a1[1],all_hi=a1[2],mean_dry_sectors=a2[0],dry_lo=a2[1],dry_hi=a2[2],rho_sector_wet_vs_flux=r[0],p=r[1]))
O=pd.DataFrame(out); Sm=pd.DataFrame(summ)
pd.set_option('display.width',250); print(O.round(3).to_string(index=False)); print(Sm.round(3).T.to_string())
O.to_csv('wind_sector_wet.csv',index=False); Sm.to_csv('wind_sector_summary.csv',index=False)
