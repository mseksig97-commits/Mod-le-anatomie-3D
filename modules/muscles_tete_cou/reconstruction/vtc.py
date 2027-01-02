import sys;sys.path.insert(0,'/tmp/lg')
import numpy as np
from vue import *
M={}
for f in sys.argv[1].split(','):
    q=np.load(f);M.update({k:q[k] for k in q.files})
b=np.load('/tmp/ep/lisse.npz');Bo=[k[:-2] for k in b.files if k.endswith('/v') and (k.split('_')[0] in('costa','vertebra','scapula','manubrium','corpus','clavicula','cartilago') or k.startswith(('os_occ','os_temp','os_par','os_front','os_sph','os_zyg','os_eth','os_nas','os_hyo','maxilla','mandib','processus','pars_alv')))]
z=dict(tete=([-100,-125,-345],[90,110,-60],.36),nuque=([-90,-60,-345],[90,110,-165],.27),visage=([-85,-125,-260],[75,20,-70],.27),tronc=([-180,-150,-960],[180,120,-250],.62),paroi=([-180,-150,-930],[180,120,-460],.45),tout=([-190,-150,-1720],[190,130,-560],1.1),haut=([-190,-150,-1010],[190,130,-560],.62),genou=([-150,-130,-1330],[150,110,-1040],.42),bas=([-150,-150,-1740],[150,130,-1230],.6),pied=([-130,-150,-1740],[130,110,-1540],.32))[sys.argv[3]]
import colorsys,zlib
import warnings
S=sys.argv[5].split(',') if len(sys.argv)>5 else []
O_=sys.argv[6].split(',') if len(sys.argv)>6 else ['']
N=[k[:-2] for k in M if k.endswith('/v') and not any(s in k for s in S if s) and any(s in k for s in O_)]
col=lambda n:(.93,.92,.86) if n.startswith(('tendo','apon','fasc','ret','tract','inter','centrum','linea','vagina','lamina')) else (lambda h:(.5+.3*(h%97)/97,.13+.25*(h%31)/31,.12+.25*(h%53)/53))(zlib.crc32(n[:-3].encode()))
g=[(M[k+'/v'].astype(float),M[k+'/t'].astype(int)) for k in N]+[os_(x) for x in Bo];cc=[col(k) for k in N]+[(.9,.84,.7)]*len(Bo)
planche([rendre(g,v,z[0],z[1],z[2],None,20,cc) for v in sys.argv[4]],sys.argv[2],len(sys.argv[4]))
