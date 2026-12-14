import numpy as np, glob, json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from datetime import datetime
P=np.load('prof.npy'); times=[datetime.fromisoformat(s) for s in json.load(open('times.json'))]
LON=(np.arange(49,1044)-48)*360/996
# normalize each frame by its own median
Pn=P/np.nanmedian(P,axis=1,keepdims=True)
fig,axs=plt.subplots(1,2,figsize=(15,6))
im=axs[0].imshow(Pn,aspect='auto',extent=[0,360,len(P)-0.5,-0.5],cmap='RdBu_r',vmin=0.85,vmax=1.15)
axs[0].set_yticks(range(0,len(P),16)); axs[0].set_yticklabels([times[i].strftime('%m-%d') for i in range(0,len(P),16)],fontsize=8)
axs[0].set_xlabel('Carrington longitude'); axs[0].set_title('median |lat|<50 brightness / frame median\n(Jun-Jul 2012, 6h cadence)')
plt.colorbar(im,ax=axs[0])
# stack in a frame rotating at the Carrington synodic rate relative to the sub-Earth point
t0=times[0]
days=np.array([(t-t0).total_seconds()/86400 for t in times])
# sub-Earth Carrington longitude L0 (synodic 13.1992 deg/day, decreasing)
L0=(360*(1-((np.array([(t-datetime(1853,11,9,12)).total_seconds()/86400 for t in times]))/27.2753 % 1)))%360
Pe=np.zeros_like(Pn)
for i in range(len(P)):
    shift=int(round(L0[i]/360*995))
    Pe[i]=np.roll(Pn[i],-shift)
im2=axs[1].imshow(Pe,aspect='auto',extent=[0,360,len(P)-0.5,-0.5],cmap='RdBu_r',vmin=0.85,vmax=1.15)
axs[1].set_xlabel('longitude relative to sub-Earth point (deg)'); axs[1].set_title('same, de-rotated to the SDO/Earth frame')
axs[1].set_yticks([]); plt.colorbar(im2,ax=axs[1])
plt.tight_layout(); plt.savefig('seam.png',dpi=90)
print('mean profile in Earth frame (every 15 deg):')
mp=np.nanmean(Pe,axis=0)
for k in range(0,995,41): print(f'  {k*360/995:6.1f} deg  {mp[k]:.4f}')
print('amplitude of mean Earth-frame profile: p5..p95 =',np.nanpercentile(mp,5),np.nanpercentile(mp,95))
