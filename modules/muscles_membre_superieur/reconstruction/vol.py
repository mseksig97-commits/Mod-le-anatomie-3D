import numpy as np
from PIL import Image
from concurrent.futures import ThreadPoolExecutor
V=np.zeros((760,608,1024,3),'u1')
def f(k):V[k-1200]=np.asarray(Image.open(f'/tmp/mus/c/{k}.png'))
with ThreadPoolExecutor(4) as p:list(p.map(f,range(1200,1960)))
np.save('/tmp/mus/v.npy',V)
