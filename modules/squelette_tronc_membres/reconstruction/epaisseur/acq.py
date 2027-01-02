import io,re,numpy as np
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen
from PIL import Image
B="https://data.lhncbc.nlm.nih.gov/public/Visible-Human/Female-Images/PNG_format/";L={}
for d in('thorax','abdomen','pelvis','thighs','legs'):
    for n in re.findall(r"avf(\d{4}[abc])\.png",urlopen(B+d+'/index.html').read().decode()):L.setdefault(n,d)
K=[f'{963-z}a' for z in(-400,-450,-500,-640,-1000,-1050,-1100,-1150,-1400,-1450,-1500,-1550)]
def f(k):
    import os
    if os.path.exists(f"/tmp/ep/{k}.png"):return 1
    if k not in L:return print('absente',k)
    a=Image.open(io.BytesIO(urlopen(B+L[k]+f'/avf{k}.png',timeout=90).read())).convert('RGB');a.save(f'/tmp/ep/{k}.png');return a
with ThreadPoolExecutor(8) as p:R=[r for r in p.map(f,K) if r]
print(R[0].size,len(R));W=Image.new('RGB',(4*512,3*304))
for i,r in enumerate(R):W.paste(r.resize((512,304)),(i%4*512,i//4*304))
W.save('/tmp/ep/w.png')
