import numpy as np
from PIL import Image
import glob, sys

for f in sorted(glob.glob('samples/*.png')):
    im = np.array(Image.open(f).convert('RGB'))
    print('===', f, im.shape)
    # find tick marks: white pixels
    g = im.max(axis=2)
    # column/row profiles of pure-white
    white = (im[:,:,0]>230)&(im[:,:,1]>230)&(im[:,:,2]>230)
    print(' white px count', white.sum())
    break

im = np.array(Image.open('samples/m360_20120301_000635_304.png').convert('RGB'))
white = (im[:,:,0]>200)&(im[:,:,1]>200)&(im[:,:,2]>200)
# Look at top rows for tick marks
for r in range(0,12):
    cols=np.where(white[r])[0]
    print('row',r,'nwhite',len(cols), cols[:40])
