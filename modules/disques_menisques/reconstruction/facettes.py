import sys;sys.path.insert(0,__file__.rsplit('/',3)[0]+'/ligaments/reconstruction')
from lig import *
def u(x):return x/np.linalg.norm(x)
def facettes(A,B,g,cos=.55,boite=None):
    """points de A et de B qui se font face à moins de g mm, et repère local"""
    a,na,_=surf(A);b,nb,KB=surf(B);lo=b.min(0)-g;hi=b.max(0)+g;m=((a>lo)&(a<hi)).all(1)
    if boite is not None:m&=((a>boite[0])&(a<boite[1])).all(1)
    a,na=a[m],na[m];d,i=KB.query(a,k=1,distance_upper_bound=g);k=np.isfinite(d);a,na,i,d=a[k],na[k],i[k],d[k];q=b[i];w=(q-a)/d[:,None].clip(1e-6)
    k=((na*nb[i]).sum(1)<-cos)&((na*w).sum(1)>cos);return a[k],q[k],d[k]
if __name__=='__main__':
    J={'atm':('mandibula','os_temporale_X',9,.5,None),'sc':('manubrium_sterni','clavicula_X',9,.5,None),'ac':('scapula_X','clavicula_X',7,.5,([-400,-100,-260],[400,100,-100])),'pubis':('os_coxae_dx','os_coxae_sn',12,.5,([-40,-100,-960],[40,20,-880]))}
    J={k:v for k,v in J.items()}
    for k,(A,B,g,c,bo) in J.items():
        for s in('dx','sn'):
            if k=='pubis' and s=='sn':continue
            a,q,d=facettes(A.replace('X',s),B.replace('X',s),g,c,None if k!='pubis' else bo);
            if not len(a):print(k,s,'rien');continue
            if k=='atm':
                m=a[:,0]<0 if s=='dx' else a[:,0]>0;a,q,d=a[m],q[m],d[m]
            M=(a+q)/2;e3=u(np.median(q-a,0));print(k,s,len(a),'gap',np.percentile(d,[5,25,50,75,95]).round(1),'c',M.mean(0).round(1),'n',e3.round(2),'ext',(np.ptp(M,axis=0)).round(1),'sd',np.sqrt(np.linalg.eigvalsh(np.cov(M.T))).round(1))
    for s in('dx','sn'):
        U,R=os_('ulna_'+s)[0],os_('radius_'+s)[0];print(s,'ulna bout',U[U[:,2].argmin()].round(1),'radius',R[R[:,2].argmin()].round(1))
