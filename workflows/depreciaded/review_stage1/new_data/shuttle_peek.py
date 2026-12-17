import requests, zlib, struct, sys, pandas as pd
from remotezip import RemoteZip
def header(url, member_pat=('_HH_','_HR_')):
    with RemoteZip(url) as z:
        names=z.namelist()
        mem=[i for i in z.infolist() if any(p in i.filename for p in member_pat) and i.filename.endswith('.csv') and 'FLUXMET' in i.filename]
        if not mem: mem=[i for i in z.infolist() if any(p in i.filename for p in member_pat) and i.filename.endswith('.csv')]
        if not mem: return names,None,None
        i=mem[0]
    r=requests.get(url,headers={'Range':f'bytes={i.header_offset}-{i.header_offset+30+2048-1}'})
    b=r.content; n,e=struct.unpack('<HH',b[26:30]); start=i.header_offset+30+n+e
    r=requests.get(url,headers={'Range':f'bytes={start}-{start+262143}'})
    d=zlib.decompressobj(-15).decompress(r.content) if i.compress_type==8 else r.content
    return names,i.filename,d.split(b'\n')[0].decode()
if __name__=='__main__':
    s=pd.read_csv(sys.argv[1]); 
    for sid in sys.argv[2:]:
        row=s[s.site_id==sid].iloc[0]; names,f,h=header(row.download_link)
        print(sid,row.data_hub,f); print([n for n in names][:20]); print([c for c in (h or '').split(',') if 'CH4' in c][:20])
