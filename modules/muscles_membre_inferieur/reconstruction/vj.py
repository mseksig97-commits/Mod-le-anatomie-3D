import numpy as np
from PIL import Image
from concurrent.futures import ThreadPoolExecutor
V=np.lib.format.open_memmap('/tmp/mus/vj.npy','w+','u1',(1041,400,640,3))
MQ=[2100, 2329]
def f(k):
    if k not in MQ:V[k-1690]=np.asarray(Image.open(f'/tmp/mus/c/{k}.png').convert('RGB'))[30:430,200:840]
with ThreadPoolExecutor(4) as p:list(p.map(f,range(1690,2731)))
for k in MQ:V[k-1690]=(V[k-1691].astype('u2')+V[k-1689]+1)//2
K=np.abs(np.diff(V[::1,::4,::4].astype('i2'),axis=0)).mean((1,2,3));m=np.median(K);print([(i+1690,round(float(x/m),1)) for i,x in enumerate(K) if x>2.2*m])
for a,b in((1975,1982),(2327,2333)):
    for k in range(a+1,b):w=(k-a)/(b-a);V[k-1690]=(V[a-1690]*(1-w)+V[b-1690]*w+.5).astype('u1')
