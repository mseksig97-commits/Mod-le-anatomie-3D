import io,re,sys,os,numpy as np
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen
from PIL import Image
B="https://data.lhncbc.nlm.nih.gov/public/Visible-Human/Female-Images/PNG_format/";L={}
for d in re.findall(r'href="([a-z_]+)/index.html"',urlopen(B+'index.html').read().decode()) or ('head','thorax','abdomen','pelvis','thighs','legs','feet'):
    try:
        n=re.findall(r"avf(\d{4})a\.png",urlopen(B+d+'/index.html').read().decode());print(d,min(n),max(n))
        for k in n:L.setdefault(int(k),d)
    except Exception as e:print(d,e)
def f(k):
    p=f'/tmp/mus/c/{k}.png'
    if os.path.exists(p):return
    if k not in L:return print('absente',k)
    for _ in range(3):
        try:
            Image.open(io.BytesIO(urlopen(B+L[k]+f'/avf{k}a.png',timeout=90).read())).convert('RGB').reduce(2).save(p);return
        except Exception as e:x=e
    print(k,x)
a,b,s=map(int,sys.argv[1:4])
with ThreadPoolExecutor(24) as p:list(p.map(f,range(a,b,s)))
