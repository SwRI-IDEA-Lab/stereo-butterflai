import numpy as np, glob, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image
c=np.load('lut.npy'); ckey=c[:,0].astype(np.int64)*65536+c[:,1].astype(np.int64)*256+c[:,2]
def dec(f):
    im=np.array(Image.open(f).convert('RGB'))[7:503,49:1044]
    flat=im.reshape(-1,3).astype(np.int64)
    key=flat[:,0]*65536+flat[:,1]*256+flat[:,2]
    return np.searchsorted(ckey,key).reshape(im.shape[:2]).astype(np.uint8)
rows=[]
cols=[]
for f in sorted(glob.glob('monthly/*.png')):
    v=dec(f)
    body=v[:, :]
    gap=(v==0)
    # longitude coverage: fraction of columns with >50% zeros within |lat|<40
    lat=np.linspace(90,-90,v.shape[0])
    band=(np.abs(lat)<40)
    sub=v[band]
    colgap=(sub==0).mean(axis=0)
    rows.append((f.split('/')[-1][5:13], gap.mean(), (colgap>0.5).mean(), 0,
                 np.median(sub[sub>0]) if (sub>0).any() else 0, (sub>150).mean()))
    cols.append(colgap)
print(f"{'date':10s} {'gapfrac':>8s} {'lonGapFrac':>10s} {'medBand':>8s} {'frac>150':>9s}")
for r in rows: print(f"{r[0]:10s} {r[1]:8.3f} {r[2]:10.3f} {r[4]:8.1f} {r[5]:9.4f}")
A=np.array(cols)
plt.figure(figsize=(13,7))
plt.imshow(A>0.5, aspect='auto', extent=[0,360,len(A)-0.5,-0.5], cmap='gray_r', interpolation='nearest')
plt.yticks(range(0,len(A),3),[r[0] for r in rows][::3],fontsize=7)
plt.xlabel('Carrington longitude'); plt.title('no-data gap (black=gap) within |lat|<40, monthly samples')
plt.tight_layout(); plt.savefig('coverage.png',dpi=90)
