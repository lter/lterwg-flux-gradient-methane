import requests, zlib, struct
from remotezip import RemoteZip
def icos_headers(id, pats=('_FLUXES_','_FLUXNET_HH_')):
    url=f'https://data.icos-cp.eu/objects/{id}'; ck={'Cookie':f'CpLicenseAcceptedFor={id}'}
    requests.get(f'https://data.icos-cp.eu/licence_accept?ids=%5B%22{id}%22%5D',allow_redirects=False)
    out={}
    with RemoteZip(url,headers=ck) as z:
        infos=[i for i in z.infolist() if i.filename.endswith('.csv') and any(p in i.filename for p in pats) and 'VARINFO' not in i.filename]
    for i in infos:
        b=requests.get(url,headers={**ck,'Range':f'bytes={i.header_offset}-{i.header_offset+2047}'}).content
        n,e=struct.unpack('<HH',b[26:30]); s=i.header_offset+30+n+e
        c=requests.get(url,headers={**ck,'Range':f'bytes={s}-{s+131071}'}).content
        d=zlib.decompressobj(-15).decompress(c) if i.compress_type==8 else c
        out[i.filename]=d.split(b'\n')[0].decode().strip().split(',')
    return out
if __name__=='__main__':
    for f,c in icos_headers('oL1SNLmzDQBfxh2fmyPmgSkO').items(): print(f,len(c),[x for x in c if 'CH4' in x])
