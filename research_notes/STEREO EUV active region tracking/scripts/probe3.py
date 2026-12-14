import numpy as np
from PIL import Image
im = np.array(Image.open('samples/m360_20120301_000635_304.png').convert('RGB')).astype(int)
# left axis ticks
white = (im[:,:,0]>200)&(im[:,:,1]>200)&(im[:,:,2]>200)
# ticks extend inward from col 48
rows=[r for r in range(6,504) if white[r,49:56].all()]
print('left tick rows:', rows)
sub = im[7:503, 49:1044]
R,G,B = sub[:,:,0],sub[:,:,1],sub[:,:,2]
print('unique colors count:', len(np.unique(sub.reshape(-1,3),axis=0)))
# sample the color table: collect unique and sort by luminance
u = np.unique(sub.reshape(-1,3),axis=0)
lum = u.sum(1)
o = np.argsort(lum)
print('darkest 10:', u[o[:10]].tolist())
print('brightest 20:', u[o[-20:]].tolist())
# how many pixels are pure white-ish
pw = (R>240)&(G>240)&(B>240)
print('pure white in map:', pw.sum(), 'of', sub.shape[0]*sub.shape[1])
# Is colormap monotone function of a scalar? check if G,B determined by R
import collections
d=collections.defaultdict(set)
for r,g,b in u: d[r].add((g,b))
multi={k:v for k,v in d.items() if len(v)>1}
print('R values with multiple (G,B):', len(multi), 'of', len(d))
print(list(multi.items())[:5])
