"""Côté gauche : repères miroir, corrections lues, mêmes règles que seg_j.py. seg_jg.py miroir.npz corrections.txt sortie"""
import sys,os
sys.path[:0]=['/tmp/mus/mi','/tmp/mus']
from seg_j import *
A=np.load(sys.argv[1]);zone=list(map(int,A['zone']));x0,x1,y0,y1,z0,z1=zone;L0=list(A['noms']);E=A['E'].copy();M,C=champs(zone);O=os_masque(OSN('sn'),x0,x1,y0,y1,z0,z1);M&=~O;M=nd.binary_opening(M,np.ones((1,2,2)))
if 'INT' in L0:
    for n in('INT','ES','EO'):q=E[1846-z0:];q[q==L0.index(n)+1]=0
if os.path.exists(sys.argv[2]):
    _,G=lire(sys.argv[2]);Q=trace(G,L0,E.shape,x0,y0,z0,z1)
    for j in np.unique(Q[Q>0]):
        for k in np.where((Q==j).any((1,2)))[0]:h=E[k];h[h==j]=0
    m=Q>0;E[m]=Q[m]
    if 'AM' in L0:q=E[2141-z0:];q[q==L0.index('AM')+1]=0
if 'PSO' in L0: #FIXINT
    ip,ii=L0.index('PSO')+1,L0.index('INT')+1
    for k in range(len(E)):
        h=E[k]
        if (h==ip).any() and (h==ii).any():h[(h==ii)&(nd.distance_transform_edt(h!=ip)<42)]=0
E[~M]=0;W=watershed(C,E.astype('i4'),mask=M);aut=[n for n in('GAS','ES','EO','INT','SAR','SM','BFS','VM') if n in L0 and (n in('GAS','ES','EO','INT') or 'GM' in L0)]
np.savez_compressed(sys.argv[3],W=W.astype('u1'),Q=E.astype('i1'),noms=L0,zone=zone,O=O,autres=aut)
