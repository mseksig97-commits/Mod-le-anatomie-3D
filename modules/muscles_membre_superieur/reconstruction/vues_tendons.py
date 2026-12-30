from vues import *
L=[vue('dx',v,[-225,-50,-420],[-100,75,-275],.35,sans=('deltoideus',)) for v in 'APRS']+[vue('dx',v,[-275,-10,-625],[-180,100,-520],.35) for v in 'APRL']+[vue('sn',v,[90,-50,-410],[215,75,-265],.35,sans=('deltoideus',)) for v in 'APLS']+[vue('sn',v,[165,-10,-610],[260,105,-505],.35) for v in 'APLR']
planche(L,'/tmp/mus/vt.png',4)
