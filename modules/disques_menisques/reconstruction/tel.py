import io,re,sys,os,numpy as np
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen
from PIL import Image,ImageDraw
B="https://data.lhncbc.nlm.nih.gov/public/Visible-Human/Female-Images/PNG_format/";L={}
for d in('thighs','legs'):
    for n in re.findall(r"avf(\d{4}[abc])\.png",urlopen(B+d+'/index.html').read().decode()):L.setdefault(n,d)
K=[f'{n}{c}' for n in range(2200,2290) for c in 'abc']
def f(k):
    p=f'/tmp/men/{k}.png'
    if os.path.exists(p):return
    if k not in L:return print('absente',k)
    for _ in range(3):
        try:Image.open(io.BytesIO(urlopen(B+L[k]+f'/avf{k}.png',timeout=90).read())).convert('RGB').save(p);return
        except Exception as e:x=e
    print(k,x)
with ThreadPoolExecutor(12) as p:list(p.map(f,K))
