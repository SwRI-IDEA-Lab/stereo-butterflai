import numpy as np, glob, json
from PIL import Image

LUT=None
def build_lut(files):
    s=set()
    for f in files:
        im=np.array(Image.open(f).convert('RGB'))
        s.update(map(tuple,np.unique(im.reshape(-1,3),axis=0).tolist()))
    c=sorted(s,key=lambda t:(t[0],t[1],t[2]))
    return c

files=sorted(glob.glob('samples/*.png'))
c=build_lut(files)
print('colors in FULL images (incl. bottom panel):',len(c))
# bottom panel has green/blue/yellow -> extra colors. restrict to map region
s=set()
for f in files:
    im=np.array(Image.open(f).convert('RGB'))[7:503,49:1044]
    s.update(map(tuple,np.unique(im.reshape(-1,3),axis=0).tolist()))
c=sorted(s,key=lambda t:(t[0],t[1],t[2]))
idx={t:i for i,t in enumerate(c)}
np.save('lut.npy', np.array(c,dtype=np.uint8))

for f in files:
    im=np.array(Image.open(f).convert('RGB'))[7:503,49:1044]
    flat=im.reshape(-1,3)
    key=flat[:,0].astype(np.int64)*65536+flat[:,1].astype(np.int64)*256+flat[:,2]
    ckey=np.array([r*65536+g*256+b for r,g,b in c])
    pos=np.searchsorted(ckey,key)
    ok=(pos<len(ckey))&(ckey[np.clip(pos,0,len(ckey)-1)]==key)
    v=pos.reshape(im.shape[:2]).astype(np.uint8)
    nbad=(~ok).sum()
    print(f.split('/')[-1], 'unmapped px', nbad,
          '| median',np.median(v), '| p1',np.percentile(v,1),'p99',np.percentile(v,99),
          '| n==255:',(v==255).sum(), '| n>=250:',(v>=250).sum())
