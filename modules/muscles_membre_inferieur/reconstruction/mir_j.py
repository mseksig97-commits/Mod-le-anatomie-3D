import sys;sys.path.insert(0,'/tmp/mus')
import numpy as np,miroir
s,osn,zone,out,e=sys.argv[1:6];A=dict(np.load(f'/tmp/mus/n_{s}dx.npz'));W=A['W'];N=list(A['noms'])
for n in A['autres']:m=(A['W0']==N.index(n)+1)&(W==0);W[m]=N.index(n)+1
A['W']=W;np.savez(f'/tmp/mus/tmp_{s}.npz',**{k:A[k] for k in('W','noms','zone')});miroir.main(f'/tmp/mus/tmp_{s}.npz',osn.split(','),list(map(int,zone.split(','))),out,float(e))
