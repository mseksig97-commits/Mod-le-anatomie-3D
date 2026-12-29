from PIL import Image,ImageDraw,ImageFont
F=lambda s:ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',s)
def pl(L,cols,sortie,titre,pied):
    w=700;r=(len(L)+cols-1)//cols;W=Image.new('RGB',(cols*w,r*(w+50)+130),(18,18,24));d=ImageDraw.Draw(W);d.text((20,18),titre,font=F(34),fill='white')
    for i,(n,t) in enumerate(L):x,y=i%cols*w,70+i//cols*(w+50);W.paste(Image.open(f'/tmp/r/{n}.png').convert('RGB'),(x,y+50));d.text((x+20,y+10),t,font=F(24),fill=(230,230,230))
    d.text((20,W.height-46),pied,font=F(22),fill=(190,190,190));W.save(sortie);print(W.size)
P='Construit par calcul, non relu. Images : Courtesy of the U.S. National Library of Medicine.'
pl([('c1','Épaule droite, capsule'),('c2','Labrum glénoïdal droit'),('c3','Coude droit, capsule'),('c4','Hanche droite, capsule'),('c5','Labrum acétabulaire droit'),('c6','Zone orbiculaire droite, vue arrière'),('c7','Genou droit, capsule, vue arrière'),('c8','Cheville droite, capsule')],4,'/tmp/cp/capsules.png','Capsules et labrums',P)
pl([('h1av','Cotyle gauche, avant'),('h1os','Cotyle gauche, corrigé'),('h2av','Tête du fémur gauche, avant'),('h2os','Tête du fémur gauche, corrigée')],2,'/tmp/cp/hanches.png','Correction de la hanche gauche','Images : Courtesy of the U.S. National Library of Medicine. Non relu.')
