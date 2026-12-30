import numpy as np
from PIL import Image
from concurrent.futures import ThreadPoolExecutor
V=np.zeros((760,410,760,3),'u1')
def f(k):V[k-1001]=np.asarray(Image.open(f'/tmp/mus/c/{k}.png'))[30:440,130:890]
with ThreadPoolExecutor(4) as p:list(p.map(f,range(1001,1761)))
np.save('/tmp/mus/vt.npy',V)
