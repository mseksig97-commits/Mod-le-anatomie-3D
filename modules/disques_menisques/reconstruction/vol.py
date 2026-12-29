import numpy as np
from PIL import Image
K=[f'{n}{c}' for n in range(2222,2264) for c in 'abc']
V=np.stack([np.asarray(Image.open(f'/tmp/men/{k}.png').crop((600,200,1450,680))) for k in K]);np.save('/tmp/men/v.npy',V);print(V.shape)
d=np.abs(np.diff(V.astype(int),axis=0)).mean((1,2,3));print(d.round(1))
