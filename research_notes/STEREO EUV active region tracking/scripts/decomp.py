import numpy as np, json
from datetime import datetime
P=np.load('prof.npy'); times=[datetime.fromisoformat(s) for s in json.load(open('times.json'))]
Pn=P/np.nanmedian(P,axis=1,keepdims=True)
N,M=Pn.shape
L0=np.array([(360*(1-(((t-datetime(1853,11,9,12)).total_seconds()/86400)/27.2753 % 1)))%360 for t in times])
sh=np.round(L0/360*M).astype(int)%M
X=Pn-1.0
f=np.zeros(M); g=np.zeros(M)
for it in range(60):
    # Carrington term
    f=np.nanmean(np.array([X[i]-np.roll(g,sh[i]) for i in range(N)]),axis=0); f-=f.mean()
    # geometry term (in Earth frame)
    g=np.nanmean(np.array([np.roll(X[i]-f,-sh[i]) for i in range(N)]),axis=0); g-=g.mean()
R=np.array([X[i]-f-np.roll(g,sh[i]) for i in range(N)])
def amp(a): return float(np.nanpercentile(a,95)-np.nanpercentile(a,5))
print(f'total  rms {np.nanstd(X):.4f}')
print(f'Carrington-fixed term  rms {np.nanstd(f):.4f}  p5-p95 amp {amp(f):.4f}')
print(f'Earth-locked  term     rms {np.nanstd(g):.4f}  p5-p95 amp {amp(g):.4f}')
print(f'residual               rms {np.nanstd(R):.4f}')
lon=np.arange(M)*360/M
print('\nEarth-locked term g(dlon), every 20 deg:')
for k in range(0,M,int(M/18)): print(f'  {lon[k]:6.1f}  {g[k]:+.4f}')
print('\npeaks of g at dlon =', lon[np.argsort(g)[-6:]].round(1), ' troughs at', lon[np.argsort(g)[:6]].round(1))
# Fourier content of g
F=np.fft.rfft(g); 
print('\n|FFT(g)| modes 1-6:', np.abs(F[1:7]).round(2))
Fc=np.fft.rfft(f); print('|FFT(f)| modes 1-6:', np.abs(Fc[1:7]).round(2))
