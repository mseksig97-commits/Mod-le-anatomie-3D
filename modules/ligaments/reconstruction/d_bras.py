from lig import *
from d_pied import L
from reperes import main_rep
H,U,R='humerus_dx','ulna_dx','radius_dx'
D={
'ligamentum_collaterale_ulnare_pars_anterior':L((H,'N',-212,74,-562),(U,'L',50,-582),6,3,wb=9),
'ligamentum_collaterale_ulnare_pars_posterior':L((H,'N',-214,80,-562),(U,'L',78,-572),7,2,wb=11),
'ligamentum_collaterale_ulnare_pars_transversa':L((U,'L',75,-577),(U,'L',59,-585),4,1.5),
'ligamentum_collaterale_radiale':L((H,'R',47,-556),(U,'R',47,-586),6,2.5,wb=11,via=[(-260,40,-576)]),
'ligamentum_quadratum':L((U,'N',-238,44,-589),(R,'N',-240,36,-590),6,1.5),
}
def coupe(n,k,o,h,ep=1.5):
    q=surf(n)[0];return q[abs((q-o)@k-h)<ep]
def crete(n1,n2,t0,t1,k_=14):
    """crêtes interosseuses : points des deux diaphyses qui se font face, niveau par niveau"""
    a,b=os_(n1)[0],os_(n2)[0];k=np.linalg.eigh(np.cov((a-a.mean(0)).T))[1][:,-1];k=k*np.sign(k[2]);o=a.mean(0);h0,h1=((a-o)@k).max(),((a-o)@k).min();A,B=[],[]
    for t in np.linspace(t0,t1,k_):
        h=h0+(h1-h0)*t;p,q=coupe(n1,k,o,h),coupe(n2,k,o,h);d,i=KT(q).query(p);j=np.argsort(d)[:15];A.append(p[j].mean(0));B.append(q[i[j]].mean(0))
    f=lambda x:nd.gaussian_filter1d(np.array(x),1,axis=0,mode='nearest');return [(n1,'W',*x) for x in f(A)],[(n2,'W',*x) for x in f(B)]
def annulaire(c):
    r,u=os_('radius_'+c)[0],os_('ulna_'+c)[0];top=r[r[:,2]>r[:,2].max()-60]
    # axe de la tête : du col vers la tête
    q=surf('radius_'+c)[0];k=np.array([(-.24 if c=='dx' else .24),.42,.88]);k/=np.linalg.norm(k);h=(q@k).max();T=q[(q@k>h-7)&(q@k<h-3)]
    ce=(T.max(0)+T.min(0))/2;N=q[(q@k>h-20)&(q@k<h-15)];k=ce-(N.max(0)+N.min(0))/2;k/=np.linalg.norm(k);ce=ce-k*1.;ra=np.percentile(np.linalg.norm((T-ce)-((T-ce)@k)[:,None]*k,axis=1),95)
    d,i=surf('ulna_'+c)[2].query(ce+0*k);e=surf('ulna_'+c)[0][i]-ce;e-=k*(e@k);e/=np.linalg.norm(e);f=np.cross(k,e);P=lambda g,s=1.1:ce+s*ra*(np.cos(np.radians(g))*e+np.sin(np.radians(g))*f)
    via=[[P(g,1.15)+k*z for z in(3,0,-3)] for g in range(75,300,30)];print('tete radiale',c,ce.round(),round(ra,1))
    a=[('ulna_'+c,'W',*(P(48,1.25)+k*z)) for z in(3,-3)];b=[('ulna_'+c,'W',*(P(-48,1.25)+k*z)) for z in(3,-3)];return dict(a=a,b=b,e=2,w=6,via=via,fixe=True)
def bras(c):
    A,B=crete('radius_'+c,'ulna_'+c,.24,.86);a,b=crete('radius_'+c,'ulna_'+c,.19,.2,2);u=reporte('ulna_dx','ulna_sn',snap(U,np.array([-232,43,-594.]))[0])[0] if c=='sn' else (-232,43,-594)
    return {'membrana_interossea_antebrachii':dict(a=A,b=B,e=1.),'ligamentum_annulare_radii':annulaire(c),'chorda_obliqua':dict(a=[('ulna_'+c,'W',*u)],b=[a[0]],e=1.5,w=4)}
def jambe(c):
    A,B=crete('tibia_'+c,'fibula_'+c,.12,.9,18);return {'membrana_interossea_cruris':dict(a=A,b=B,e=1.)}
if __name__=='__main__':
    r={**faire(D),**faire(bras('dx')),**faire(jambe('dx'))};montre(None,'coude.png',[H,U,R],[-285,22,-628],[-195,112,-533],'APRL',.2,None,2,res=r)
    lo,hi=os_(R)[0].min(0)-12,os_(R)[0].max(0)+14;montre(None,'avantbras.png',[H,U,R],lo,hi,'AR',.3,None,2,res=r)
    lo,hi=os_('tibia_dx')[0].min(0)-12,os_('tibia_dx')[0].max(0)+12;montre(None,'jambe.png',['tibia_dx','fibula_dx'],lo,hi,'AR',.6,None,2,res=r,gr=20)
