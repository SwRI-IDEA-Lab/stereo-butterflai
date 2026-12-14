import numpy as np
from PIL import Image
c=np.load('lut.npy'); ckey=c[:,0].astype(np.int64)*65536+c[:,1].astype(np.int64)*256+c[:,2]
def dec(f):
    im=np.array(Image.open(f).convert('RGB'))[7:503,49:1044]
    flat=im.reshape(-1,3).astype(np.int64)
    key=flat[:,0]*65536+flat[:,1]*256+flat[:,2]
    return np.searchsorted(ckey,key).reshape(im.shape[:2]).astype(np.uint8)
for f in ['samples/m360_20120301_000635_304.png','samples/m360_20140901_073829_304.png']:
    v=dec(f); print('==',f)
    h=np.bincount(v.ravel(),minlength=256)
    print(' top-of-range counts 200..255:', {i:int(h[i]) for i in range(200,256) if h[i]})
    print(' counts 150..200 sum', h[150:200].sum(), ' 100..150', h[100:150].sum(), ' v==0', h[0])
    # neighbors of white
    w=(v==255)
    from scipy import ndimage
    d=ndimage.binary_dilation(w,np.ones((3,3)))&~w
    print(' ring around white: mean',v[d].mean(),'max',v[d].max(),'n',d.sum())
    # labeled white components
    lab,n=ndimage.label(w,np.ones((3,3)))
    sz=np.bincount(lab.ravel())[1:]
    print(' white components:',n,'sizes min/med/max',sz.min(),int(np.median(sz)),sz.max())
