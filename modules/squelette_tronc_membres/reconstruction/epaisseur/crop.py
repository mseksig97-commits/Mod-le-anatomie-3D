import json,numpy as np
from PIL import Image,ImageDraw
Z=np.load('/tmp/ex4/tout.npz');J=[]
def coupe(v,t,z):   # segments de la section
    a=v[t];s=a[...,2]-z;P=[]
    for i,j in((0,1),(1,2),(2,0)):
        m=s[:,i]*s[:,j]<0;w=(s[:,i]/(s[:,i]-s[:,j]+1e-12))[:,None];p=np.where(m[:,None],a[:,i]+w*(a[:,j]-a[:,i]),np.nan);P.append(p[:,:2])
    P=np.stack(P,1);k=np.isfinite(P[...,0]).sum(1)==2;P=P[k];return np.array([q[np.isfinite(q[:,0])] for q in P]) if len(P) else np.zeros((0,2,2))
if __name__=='__main__':
    W=Image.new('RGB',(2048,1216*2));f=0
    for k,z in enumerate((-1000,-1100,-1400,-1500)):
        im=Image.open(f'/tmp/ep/{963-z}a.png').convert('RGB');D=ImageDraw.Draw(im)
        for n in('femur_dx','femur_sn','tibia_dx','tibia_sn','fibula_dx','fibula_sn'):
            for s in coupe(Z[n+'/v'],Z[n+'/t'],z+.013):D.line([(1024+x/.33,568-y/.33) for x,y in s],fill=(0,255,0),width=2)
        W.paste(im.crop((450,0,1474+0,608*2)).resize((1024,1216)),(k%2*1024,k//2*1216))
    W.resize((1024,1216)).save('/tmp/ep/cr.png')
