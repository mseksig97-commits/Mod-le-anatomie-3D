import numpy as np,json
from scipy.spatial import ConvexHull
from scipy.spatial.distance import pdist
Z=np.load('/tmp/ep/lisse.npz');A=np.load('/tmp/ep/lisse-260.npz')
def L(z,n):
    v=z[n+'/v'].astype(float);return round(pdist(v[ConvexHull(v).vertices]).max(),1)
def V(z,n):
    v=z[n+'/v'].astype(float);t=z[n+'/t'];return round(abs(np.einsum('ij,ij->i',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])).sum()/6000),1)
for b in('femur','tibia','fibula','patella','calcaneus','talus','os_naviculare','os_coxae','humerus'):
    for c in('dx','sn'):
        n=f'{b}_{c}';print(n,'long',L(A,n),L(Z,n),'vol',V(A,n),V(Z,n))
s=json.load(open('/home/user/Mod-le-anatomie-3D/modules/squelette_tronc_membres/structures.json'))
for x in s:
    if x['id'][:-3] in('femur','tibia','fibula','patella','calcaneus','talus','os_naviculare','os_coxae','humerus'):print(x['id'],[(m['nom'],m['valeur'],m.get('valeur_modele')) for m in x['mesures']],x['geometrie']['methode'][:90])
