import numpy as np
from PIL import Image
im = np.array(Image.open('samples/m360_20120301_000635_304.png').convert('RGB'))
white = (im[:,:,0]>200)&(im[:,:,1]>200)&(im[:,:,2]>200)
H,W,_=im.shape
# rows that are near-continuous white across 48..1044
for r in range(H):
    seg = white[r,48:1045]
    if seg.mean()>0.9: print('full-white row', r)
print('---columns---')
for c in range(W):
    seg = white[6:510,c]
    if seg.mean()>0.9: print('full-white col', c)
