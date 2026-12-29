import re,subprocess,numpy as np,hashlib
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen
from PIL import Image
B="https://data.lhncbc.nlm.nih.gov/public/Visible-Human/Female-Images/radiological"
def lire(n):
    try: r=urlopen(f"{B}/normalCT/c_vf{n}.fre.Z",timeout=60).read()
    except Exception as e: return n,None,str(e)
    p=subprocess.run(["gzip","-dc"],input=r,capture_output=True).stdout
    return n,np.frombuffer(p[-512*512*2:],">i2").reshape(512,512).astype(np.int16)-1024,len(p)
with ThreadPoolExecutor(12) as e: R=list(e.map(lire,range(990,1211)))
print('absentes',[r[0] for r in R if r[1] is None])
R=[r for r in R if r[1] is not None];print(R[0][0],R[-1][0]);V=np.stack([r[1] for r in R]);np.savez_compressed('tete.npz',uh=V,n0=R[0][0])
b=(V>250).sum((1,2));print('os par coupe',b[::8]);i=np.argwhere(V>250);print(i.min(0),i.max(0),'max',V.max(),(V>2500).sum())
print('coupes metal',[(R[k][0],int(c)) for k,c in enumerate((V>2500).sum((1,2))) if c>5])
def s(a):return Image.fromarray((np.clip((a+200)/1600,0,1)*255).astype('uint8'))
m=np.clip(V,0,2500).astype(np.float32)
A=[s(m.max(1)*.8),s(m.max(2)*.8),s(V[:,:,256]),s(V[:,:,220])]
A=[a.resize((512,int(a.height/.488))) for a in A];W=Image.new('L',(1032,A[0].height*2+8))
for k,a in enumerate(A):W.paste(a,(k%2*520,k//2*(a.height+8)))
W.save('proj.png')
T=[s(V[k]) for k in range(20,200,15)];W=Image.new('L',(2048,1536))
for k,a in enumerate(T):W.paste(a,(k%4*512,k//4*512))
W.save('ax.png')
