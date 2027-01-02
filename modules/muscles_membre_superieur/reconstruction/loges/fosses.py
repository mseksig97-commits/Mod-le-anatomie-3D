"""Remplissage des fosses de la scapula. Des sections sagittales (y, z), choisies d'après l'os, sont interpolées le long de x :
le muscle occupe tout l'espace entre le fond de la fosse, l'épine et un dessus presque plat. L'os est soustrait ensuite."""
import numpy as np
from scipy.interpolate import PchipInterpolator as PC
def sg(x,a,b):t=np.clip((x-a)/(b-a),0,1);return t*t*(3-2*t)
# x : bord antérieur A, bord postérieur S contre l'épine, trois points dans l'os du fond, bombement du dessus (mm)
SUPRA={-66:((41,-305),(74,-317),(52,-311.5),(64,-315.5),(72,-318.5),2),-78:((49,-312.5),(74,-316),(55,-314),(64,-315.5),(73,-318),8),
-88:((48,-313),(69,-305),(53,-314.5),(62,-314),(69,-310),5),-98:((43,-313),(62,-298.5),(50,-314.5),(57,-314.5),(64,-308),4.5),
-108:((24,-309),(55,-292),(32,-313),(45,-314.5),(59,-307),4),-118:((18,-299),(48,-287.5),(27,-311.5),(36,-313.5),(52,-303),3.5),
-127:((13,-300),(41,-285),(24,-309),(34,-316),(43,-303),3),-135:((6,-296),(35,-288.5),(13,-296),(23,-294.5),(34,-298),6),-150:((0,-295),(26,-288),(8,-293.5),(17,-293),(25,-294),3.5)}
# x : bord sous l'épine, haut et bas de l'os, raccord avec la face superficielle
INFRA={-98:((74,-317),(62,-317),(62,-330),(84,-332)),-108:((68,-306),(56,-306),(53,-322),(81,-326)),-118:((56,-299),(50,-299),(46,-325),(75,-323)),-127:((53,-299),(46,-299),(39,-322),(69,-319)),-138:((46,-299),(36,-300),(34,-318),(60,-318)),-152:((40,-297),(27,-299),(24,-318),(52,-320))}
# x : raccord avec la face superficielle de l'infra-épineux, bord inférieur superficiel, bord inférieur profond, haut contre l'infra-épineux ou l'os
MINOR={-114:((77,-366),(79,-383),(72,-385),(66,-368)),-120:((74,-357),(77,-381),(72,-385),(60,-357)),-126:((69,-349),(74,-372),(68,-380),(56,-352)),-132:((65,-342),(69,-362),(60,-370),(52,-348)),
-138:((60,-335),(63,-354),(53,-362),(46,-343)),-146:((53.5,-330),(56,-349),(45,-357),(38,-337)),-154:((45.5,-326),(47,-346),(35,-354),(26,-332)),-162:((39,-324),(40,-346),(24,-352),(18,-332)),-170:((32,-325),(32,-345),(14,-352),(10,-326)),-177:((22,-326),(20,-344),(6,-350),(6,-326))}
def _poly(S,q,k,dessus=None):
    xs=np.array(sorted(S));P=[]
    for x in xs:
        s=S[x]
        if dessus:
            A,B=np.array(s[0],float),np.array(s[1],float);n=np.array([-(B-A)[1],(B-A)[0]]);n/=np.linalg.norm(n);P.append([A,A+(B-A)*.28+n*s[5],A+(B-A)*.72+n*s[5],B,s[4],s[3],s[2]])
        else:P.append([s[0],s[1],s[2],s[3]])
    P=np.array(P,float);x=np.clip(q[...,0],xs[0],xs[-1]);V=PC(xs,P)(x);E=[]
    c=V.mean(-2);m=V.shape[-2]
    for i in range(m):
        a,b=V[...,i,:],V[...,(i+1)%m,:];n=np.stack([(b-a)[...,1],-(b-a)[...,0]],-1);n/=np.maximum(np.linalg.norm(n,axis=-1,keepdims=True),1e-6)
        n*=np.where(((c-a)*n).sum(-1,keepdims=True)>0,-1,1);E.append(((q[...,1:]-a)*n).sum(-1))
    return k*np.logaddexp.reduce(np.array(E)/k,0)
def remplir(n,q,d):
    x=q[...,0]
    if n=='supraspinatus':
        f=_poly(SUPRA,q,.6,True)-.8;f=np.maximum(f,x+63.5);w=sg(-x,134,148);y=np.interp(x,[-176,-166,-160,-150,-142,-134,-126],[-30,-8,-3,5,10,8,0]);return np.logaddexp(((1-w)*f+w*d)/1.5,(y-q[...,1])/1.5)*1.5      # bord antérieur derrière le tendon du chef long du biceps
    if n=='teres_minor':
        f=np.logaddexp((_poly(MINOR,q,1.5)-1)/1.5,(x+113)/1.5)*1.5;f=np.logaddexp(f/1.,(-175.5-x)/1.);return f
    if n=='infraspinatus':
        f=_poly(INFRA,q,1.)-1+14*sg(x,-106,-90)+14*sg(-x,142,164);k=3.;return -k*np.logaddexp(-d/k,-f/k)
    return d
