"""Télécharge les cryosections du cou, recadrées ; usage : tel.py n0 n1 pas x0 x1 y0 y1 sortie.npy"""
import io,sys,numpy as np
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen
from PIL import Image
B="https://data.lhncbc.nlm.nih.gov/public/Visible-Human/Female-Images/PNG_format/"
n0,n1,p,x0,x1,y0,y1=map(int,sys.argv[1:8]);K=[f'{n}{c}' for n in range(n0,n1+1) for c in 'abc'][::p]
def f(k):
    for d in(('head','thorax') if int(k[:4])<1280 else ('thorax','head')):
        for _ in range(3):
            try:return np.asarray(Image.open(io.BytesIO(urlopen(B+d+f'/avf{k}.png',timeout=90).read())).convert('RGB'))[y0:y1,x0:x1]
            except Exception as e:
                if '404' in str(e) or '403' in str(e):break
    print('absente',k);return np.zeros((y1-y0,x1-x0,3),'uint8')
with ThreadPoolExecutor(10) as e:V=np.stack(list(e.map(f,K)))
np.save(sys.argv[8],V);print(V.shape)
