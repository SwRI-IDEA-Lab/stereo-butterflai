import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
c=np.load('lut.npy'); ckey=c[:,0].astype(np.int64)*65536+c[:,1].astype(np.int64)*256+c[:,2]
def dec(f):
    im=np.array(Image.open(f).convert('RGB'))[7:503,49:1044]
    flat=im.reshape(-1,3).astype(np.int64)
    key=flat[:,0]*65536+flat[:,1]*256+flat[:,2]
    return np.searchsorted(ckey,key).reshape(im.shape[:2]).astype(np.uint8)
v=dec('samples/m360_20120301_000635_304.png').astype(float)
ann=(v>=255)
v2=v.copy(); v2[ann]=np.nan
ext=[0,360,-90,90]
fig,axs=plt.subplots(3,1,figsize=(14,11))
axs[0].imshow(v2,extent=ext,aspect='auto',cmap='inferno',vmin=0,vmax=200); axs[0].set_title('decoded byte value (annotations NaN) 2012-03-01')
m=v2>120
axs[1].imshow(m,extent=ext,aspect='auto',cmap='gray'); axs[1].set_title('threshold v>120')
m2=v2>150
axs[2].imshow(m2,extent=ext,aspect='auto',cmap='gray'); axs[2].set_title('threshold v>150')
for a in axs: a.set_xticks(range(0,361,30)); a.set_yticks([-90,-60,-30,0,30,60,90]); a.grid(alpha=.2)
plt.tight_layout(); plt.savefig('fig1.png',dpi=85)
print('median',np.nanmedian(v2),'p90',np.nanpercentile(v2,90),'p99',np.nanpercentile(v2,99),'p99.9',np.nanpercentile(v2,99.9))
print('frac>120',np.nanmean(v2>120),'frac>150',np.nanmean(v2>150))
