import rdata,pandas as pd,numpy as np,sys,glob,os,warnings; warnings.filterwarnings('ignore')
for f in sys.argv[1:]:
    s=os.path.basename(f).split('_')[0]; out=f'{s}_LE.csv.gz'
    if os.path.exists(out): continue
    try:
        c=rdata.conversion.convert(rdata.parser.parse_file(f))['min30.list']
        def g(k,col,qf=None):
            d=c[k]; v=pd.to_numeric(d[col],errors='coerce')
            if qf: v=v.where(pd.to_numeric(d[qf],errors='coerce')==0)
            return pd.Series(v.values,index=pd.to_datetime(d['timeBgn'].astype(str),utc=True)).groupby(level=0).mean()
        o=pd.DataFrame({'LE':g('F_LE','turb','turb.qfFinl'),'LE_nsae':g('F_LE','nsae','nsae.qfFinl'),'FC':g('F_co2','turb','turb.qfFinl'),'NEE':g('F_co2','nsae','nsae.qfFinl')})
        sw=c['SWin']; sw=sw[sw.TowerPosition.astype(str)==str(sw.TowerPosition.astype(str).max())] if 'TowerPosition' in sw else sw
        o=o.join(pd.Series(pd.to_numeric(sw['mean'],errors='coerce').values,index=pd.to_datetime(sw['timeBgn'].astype(str),utc=True)).groupby(level=0).mean().rename('SW_IN'),how='left')
        o.index.name='utc'; o.reset_index().to_csv(out,index=False,compression='gzip')
        print(s,len(o),o.index.min().date(),o.index.max().date(),o.notna().sum().to_dict(),flush=True)
        os.remove(f)
    except Exception as e: print(s,'FAIL',str(e)[:120],flush=True)
