"""ovl.py x0 x1 y0 y1 coupes sortie ech col os... : contour des os recalés"""
import sys,json,subprocess,numpy as np
from scipy.spatial.transform import Rotation as Ro
from PIL import Image,ImageDraw
def transf(n,v):
    r=json.load(open(f'/tmp/mus/rec_{n}.json'));c=np.array(r['c']);return (v-c)@Ro.from_rotvec(r['r']).as_matrix().T+c+r['t']
def segs(v,t,z):
    d=v[:,2]-z;s=d[t]>0;k=s.any(1)&~s.all(1);T=t[k];S=s[k];out=[]
    for tr,ss in zip(T,S):
        p=[]
        for a,b in((0,1),(1,2),(2,0)):
            if ss[a]!=ss[b]:
                A,B=v[tr[a]],v[tr[b]];w=(z-A[2])/(B[2]-A[2]);p.append((A+w*(B-A))[:2])
        out.append(p)
    return out
if __name__=='__main__':
    x0,x1,y0,y1=map(int,sys.argv[1:5]);K=[int(k) for k in sys.argv[5].split(',')];e=float(sys.argv[7]);nc=int(sys.argv[8])
    subprocess.run([sys.executable,'/tmp/mus/voir.py']+sys.argv[1:9]);W=Image.open(sys.argv[6]);D=ImageDraw.Draw(W);w,h=int((x1-x0)*e),int((y1-y0)*e);Z=np.load('/tmp/ep/lisse.npz')
    for n in sys.argv[9:]:
        v=transf(n,Z[n+'/v'].astype(float));t=Z[n+'/t']
        for i,k in enumerate(K):
            for q in segs(v,t,963-k):
                D.line([(i%nc*w+((1024+x/.33)/2-x0)*e,i//nc*h+((568-y/.33)/2-y0)*e) for x,y in q],fill=(0,255,0))
    W.save(sys.argv[6])
