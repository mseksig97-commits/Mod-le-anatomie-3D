import re,subprocess,numpy as np
from PIL import Image,ImageDraw
from scipy.ndimage import map_coordinates as mc
R=[];X=np.arange(-60,60,.4);Y=np.arange(-90,-0,.4)
for n in range(1195,1330):
    t=open(f'/tmp/vhf/hd/{n}.txt',encoding='latin-1').read();p=float(re.search(r'Image pixel size - X[.]*: *(-?[\d.]+)',t).group(1))
    b=subprocess.run(['gzip','-dc',f'/tmp/vhf/ct/{n}.Z'],capture_output=True).stdout;im=np.frombuffer(b[-524288:],'>i2').reshape(512,512).astype(float)-1024
    if n in(1195,1240,1329):print(n,p)
    yy,xx=np.meshgrid(Y/p+255.5,X/p+255.5,indexing='ij');R.append(mc(im,[yy,xx],order=1))
V=np.array(R,'f4');np.savez('/tmp/lx/ct.npz',V=V,z=-38.-np.arange(194,329),x=X,y=Y);print(V.shape)
I=[]
for k in range(15,95,5):
    m=Image.fromarray((np.clip((V[k]+150)/900,0,1)*255).astype('uint8')).resize((480,360));d=ImageDraw.Draw(m);d.text((3,3),f'z{-38-194-k}',fill=255)
    for t in range(-60,60,10):d.text(((t+60)*4,348),str(t),fill=255)
    for t in range(-90,0,10):d.text((0,(t+90)*4),str(t),fill=255)
    I.append(m)
W=Image.new('L',(1920,1440))
for i,m in enumerate(I):W.paste(m,(i%4*480,i//4*360))
W.save('/tmp/lx/ct.png')
