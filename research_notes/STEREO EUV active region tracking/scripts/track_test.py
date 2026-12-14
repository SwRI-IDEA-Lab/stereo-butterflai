import numpy as np, glob, json
from PIL import Image
from scipy import ndimage
from datetime import datetime

c=np.load('lut.npy'); ckey=c[:,0].astype(np.int64)*65536+c[:,1].astype(np.int64)*256+c[:,2]
R0,R1,C0,C1=7,503,49,1044           # interior rows/cols
LAT=np.linspace(90-180/497*0.5, -90+180/497*0.5, R1-R0)  # approx cell centres
LON=(np.arange(C0,C1)-48)*360/996

def dec(f):
    im=np.array(Image.open(f).convert('RGB'))[R0:R1,C0:C1]
    flat=im.reshape(-1,3).astype(np.int64)
    key=flat[:,0]*65536+flat[:,1]*256+flat[:,2]
    return np.searchsorted(ckey,key).reshape(im.shape[:2]).astype(np.uint8)

files=sorted(glob.glob('block/*.png'))
def ts(f):
    s=f.split('/')[-1]; return datetime.strptime(s[5:20],'%Y%m%d_%H%M%S')

# --- 1. longitude brightness profile vs time (seam systematic) ---
prof=[];times=[]
for f in files:
    v=dec(f).astype(float); v[v>=255]=np.nan
    band=np.abs(LAT)<50
    prof.append(np.nanmedian(v[band],axis=0)); times.append(ts(f))
P=np.array(prof)
np.save('prof.npy',P); json.dump([t.isoformat() for t in times],open('times.json','w'))
print('profile shape',P.shape,'global median',np.nanmedian(P))

# --- 2. detection + frame-to-frame persistence test ---
lat2=LAT[:,None]
def detect(v, thr):
    v=v.astype(float); ann=v>=255; v[ann]=np.nan
    bg=np.nanmedian(v[np.abs(LAT)<60])
    m=(v>thr*bg)
    m=ndimage.binary_closing(m,np.ones((3,3)))
    m=ndimage.binary_opening(m,np.ones((3,3)))
    # wrap longitude: label on doubled array then merge
    lab,n=ndimage.label(np.concatenate([m,m],axis=1),np.ones((3,3)))
    lab=lab[:, :m.shape[1]]
    objs=[]
    w=np.cos(np.deg2rad(lat2))*np.ones_like(m,dtype=float)*(360/996)*(180/497)
    for i in np.unique(lab):
        if i==0: continue
        sel=lab==i
        a=w[sel].sum()
        if a<4: continue   # deg^2 on sphere-weighted
        yy,xx=np.nonzero(sel)
        wt=w[sel]
        la=(LAT[yy]*wt).sum()/wt.sum()
        # circular mean longitude
        th=np.deg2rad(LON[xx]); lo=np.rad2deg(np.arctan2((np.sin(th)*wt).sum(),(np.cos(th)*wt).sum()))%360
        objs.append(dict(area=float(a),lat=float(la),lon=float(lo),npix=int(sel.sum())))
    return m,objs

for thr in [1.6,1.9,2.2]:
    v=dec(files[0]); m,objs=detect(v,thr)
    print(f'thr={thr}x bg -> {len(objs)} objects, total area {sum(o["area"] for o in objs):.0f} deg^2, '
          f'median area {np.median([o["area"] for o in objs]):.1f}')
