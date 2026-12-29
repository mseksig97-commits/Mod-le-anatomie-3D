import re,subprocess,numpy as np
from PIL import Image,ImageDraw
from scipy.ndimage import map_coordinates as mc
R=[];X=np.arange(-60,60,.4);Y=np.arange(-90,-0,.4)
for n in range(1180,1230):
    t=open(f'/tmp/vhf/hd/{n}.txt',encoding='latin-1').read();p=float(re.search(r'Image pixel size - X[.]*: *(-?[\d.]+)',t).group(1))
    b=subprocess.run(['gzip','-dc',f'/tmp/vhf/ct/{n}.Z'],capture_output=True).stdout;im=np.frombuffer(b[-524288:],'>i2').reshape(512,512).astype(float)-1024
    pass
    yy,xx=np.meshgrid(Y/p+255.5,X/p+255.5,indexing='ij');R.append(mc(im,[yy,xx],order=1))
V=np.array(R,'f4');np.savez('/tmp/lx/ct_h.npz',V=V,z=-38.-np.arange(179,229),x=X,y=Y);print(V.shape)
