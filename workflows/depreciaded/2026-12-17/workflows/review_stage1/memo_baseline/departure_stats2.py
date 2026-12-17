import pandas as pd,numpy as np,sys
f=sys.argv[1]; m=pd.read_csv(f); m=m[~m.SITE_ID.isin(['KONA','US-JRn'])]
rng=np.random.default_rng(1)
print(f, 'n',len(m),'above MeMo',round((m.delta_MeMo2>0).mean(),3))
for c in ['strong sink','weak sink','weak source','strong source']:
    x=m[m.cls==c].delta_MeMo2.values
    b=[rng.choice(x,len(x)).mean() for _ in range(5000)]
    print(f"{c:14s} n={len(x):2d} mean {x.mean():+.2f} ({np.percentile(b,2.5):.2f} to {np.percentile(b,97.5):.2f})")
