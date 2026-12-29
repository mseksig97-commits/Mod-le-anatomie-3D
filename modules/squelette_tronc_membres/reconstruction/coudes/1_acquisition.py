import io,numpy as np,re,sys
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen
from PIL import Image
B="https://data.lhncbc.nlm.nih.gov/public/Visible-Human/Female-Images/PNG_format/"
L={}
for d in('thorax','abdomen'):
    for n in re.findall(r"avf(\d{4}[abc])\.png",urlopen(B+d+'/index.html').read().decode()): L.setdefault(n,d)
K=[f'{n}{c}' for n in range(1400,1640) for c in'abc'];print('absentes',[k for k in K if k not in L])
def f(k):
    if k not in L:return None
    for _ in range(3):
        try:
            a=np.asarray(Image.open(io.BytesIO(urlopen(B+L[k]+f'/avf{k}.png',timeout=90).read())).convert('RGB'));return a[40:760,230:650],a[40:760,1500:1920],a[::16,::16]
        except Exception as e:er=e
    print('echec',k,er)
with ThreadPoolExecutor(12) as p:R=list(p.map(f,K))
Z=np.zeros((720,420,3),np.uint8)
np.save('/tmp/cryo/gauche_img.npy',np.stack([r[0] if r else Z for r in R]));np.save('/tmp/cryo/droite_img.npy',np.stack([r[1] if r else Z for r in R]))
np.save('/tmp/cryo/mini.npy',np.stack([r[2] if r else np.zeros((76,128,3),np.uint8) for r in R]));print('fini',len(R),sum(r is not None for r in R))
