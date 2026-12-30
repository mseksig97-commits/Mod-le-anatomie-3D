import numpy as np
A=np.load('/tmp/mus/vt.npy',mmap_mode='r');B=np.load('/tmp/mus/vj.npy',mmap_mode='r')
V=np.lib.format.open_memmap('/tmp/mus/vk.npy','w+','u1',(1251,400,640,3))
V[:210]=A[479:689,:400,70:710];V[210:]=B;V.flush()
print(np.abs(A[700,:400,70:710].astype(int)-B[11]).max())
