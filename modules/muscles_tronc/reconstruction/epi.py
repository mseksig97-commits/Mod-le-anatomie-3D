import sys;sys.path[:0]=['/tmp/mus']
import json,numpy as np
from scipy.spatial.transform import Rotation as Ro
Z=np.load('/tmp/ep/lisse.npz');K=[1250,1290,1330,1345,1358,1370,1392,1405,1425,1440,1470,1505,1530,1560,1590,1620,1680];X=[521,527,530,532,531,533,532,534,537,537,540,540,541,541,540,542,540]
for n in ['vertebra_thoracica_%02d'%i for i in range(1,13)]+['vertebra_lumbalis_%d'%i for i in range(1,5)]:
    r=json.load(open(f'rec0/{n}.json'));R0=Ro.from_rotvec(r['r']).as_matrix();c=np.array(r['c']);t=np.array(r['t']);v=Z[n+'/v'].astype(float);w=(v-c)@R0.T+c+t
    o=w[w[:,1]<np.percentile(w[:,1],40)].mean(0);e=w[w[:,1]>np.percentile(w[:,1],97)].mean(0);k=963-e[2];x=(1024+e[0]/.33)/2-.25;xc=(1024+o[0]/.33)/2-.25;xr=np.interp(k,K,X);L=e[1]-o[1]
    a=np.degrees(np.arctan2((xr-x)*.66,L));print(n[-12:],'k%.0f corps x%.0f, épine x%.0f lue %.0f, lacet %.1f'%(k,xc,x,xr,a))
    M=Ro.from_euler('z',-a,degrees=True).as_matrix();q=(e-o)@M.T+o
    if abs((1024+q[0]/.33)/2-.25-xr)>1.5:M=M.T
    if abs(a)<2 or abs(a)>14:M=np.eye(3)
    json.dump(dict(t=(M@(c+t-o)+o-c).tolist(),r=Ro.from_matrix(M@R0).as_rotvec().tolist(),c=r['c']),open(f'/tmp/mus/rec_{n}.json','w'))
