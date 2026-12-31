import sys;sys.path[:0]=['/tmp/sy','/tmp/mu'];import numpy as np
from vos import vue,bande
R={}
for n in('infraspinatus','supraspinatus','subscapularis'):R.update(np.load(f'c_{n}.npz'))
np.savez('coiffe.npz',**R);o=np.load('/tmp/ep/lisse.npz')
d={k:x for k,x in R.items() if k[-2:] in('/v','/t')}
for b in('scapula_dx','humerus_dx','clavicula_dx'):d[b+'/v'],d[b+'/t']=o[b+'/v'],o[b+'/t']
c=np.array([-120,40,-345.]);tt=lambda n:'clavic' not in n
from PIL import Image
L=[vue(d,tt,c,a,92,n=700,asp=.95) for a in((0,-1,0),(.45,-.84,-.31),(0,1,0),(-.45,.84,.0),(1,-.2,0),(-1,.2,0),(.6,-.5,-.6),(.05,.1,-1))]
R=Image.new('RGB',(L[0].width*4,1400))
for i,x in enumerate(L):R.paste(x,(i%4*L[0].width,i//4*700))
R.save('v1.png')
