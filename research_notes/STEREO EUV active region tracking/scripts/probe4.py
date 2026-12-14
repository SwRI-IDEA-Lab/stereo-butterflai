import numpy as np, glob
from PIL import Image
allc=set()
for f in sorted(glob.glob('samples/*.png')):
    img=Image.open(f)
    print(f, img.mode, getattr(img,'palette',None) is not None)
    im=np.array(img.convert('RGB'))
    sub=im[7:503,49:1044].reshape(-1,3)
    u=np.unique(sub,axis=0)
    allc.update(map(tuple,u.tolist()))
    print('   n unique in map:',len(u))
print('union unique colors across samples:', len(allc))
c=sorted(allc, key=lambda t:(t[0],t[1],t[2]))
print('monotone check: R nondecr', all(c[i][0]<=c[i+1][0] for i in range(len(c)-1)))
print('first 5',c[:5]); print('last 5',c[-5:])
# check strictly increasing in lexicographic => unique mapping
print('n=',len(c))
