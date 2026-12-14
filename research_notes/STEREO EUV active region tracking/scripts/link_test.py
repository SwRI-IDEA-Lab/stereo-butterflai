import numpy as np, glob, json
from PIL import Image
from scipy import ndimage
from datetime import datetime
c=np.load('lut.npy'); ckey=c[:,0].astype(np.int64)*65536+c[:,1].astype(np.int64)*256+c[:,2]
R0,R1,C0,C1=7,503,49,1044
LAT=np.linspace(90,-90,R1-R0); LON=(np.arange(C0,C1)-48)*360/996
W=np.cos(np.deg2rad(LAT))[:,None]*np.ones((R1-R0,C1-C0))*(360/996)*(180/497)
def dec(f):
    im=np.array(Image.open(f).convert('RGB'))[R0:R1,C0:C1]
    fl=im.reshape(-1,3).astype(np.int64)
    return np.searchsorted(ckey,fl[:,0]*65536+fl[:,1]*256+fl[:,2]).reshape(im.shape[:2]).astype(np.uint8)
def mask(f,thr=1.9,amin=15):
    v=dec(f).astype(float); v[v>=255]=np.nan
    bg=np.nanmedian(v[np.abs(LAT)<60]); m=np.nan_to_num(v,nan=0)>thr*bg
    m=ndimage.binary_opening(ndimage.binary_closing(m,np.ones((3,3))),np.ones((3,3)))
    lab,n=ndimage.label(np.concatenate([m,m],1),np.ones((3,3))); lab=lab[:,:m.shape[1]]
    out=np.zeros_like(lab); k=0
    for i in range(1,n+1):
        sel=lab==i
        if sel.sum()==0: continue
        if W[sel].sum()<amin: continue
        k+=1; out[sel]=k
    return out,k
files=sorted(glob.glob('block/*.png'))
prev,pn=mask(files[0]); ious=[]; nobj=[pn]; matched=[]
for f in files[1:40]:
    cur,cn=mask(f); nobj.append(cn)
    mm=0
    for i in range(1,pn+1):
        a=prev==i
        ov=np.bincount(cur[a],minlength=cn+1); ov[0]=0
        if ov.max()>0:
            j=ov.argmax(); b=cur==j
            iou=W[a&b].sum()/W[a|b].sum(); ious.append(iou); mm+=1
    matched.append(mm/max(pn,1)); prev,pn=cur,cn
print('objects/frame: mean %.1f  min %d max %d'%(np.mean(nobj),min(nobj),max(nobj)))
print('frame-to-frame (6h) best-overlap IoU: median %.3f  p10 %.3f  p90 %.3f'%(np.median(ious),np.percentile(ious,10),np.percentile(ious,90)))
print('fraction of objects with ANY overlap in next frame: %.3f'%np.mean(matched))
