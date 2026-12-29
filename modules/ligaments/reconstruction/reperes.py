from vue import *
# repères en miroir à gauche : x vers le bord ulnaire ou médial, y dorsal ou postérieur, z proximal ou dorsal, des deux côtés
def main_rep(c='dx'):
    m=lambda n:os_(n+'_'+c)[0];M=m('os_metacarpi_3');P=os_('os_capitatum_'+c)[0].mean(0);D=os_('phalanx_proximalis_manus_3_'+c)[0].mean(0);z=P-D;z/=np.linalg.norm(z)
    x=m('os_metacarpi_5').mean(0)-m('os_metacarpi_2').mean(0);x-=z*(x@z);x/=np.linalg.norm(x);y=np.cross(z,x)*(1 if c=='dx' else -1);return P,np.stack([x,y,z])
def pied_rep(c='dx'):
    m=lambda n:os_(n+'_'+c)[0].mean(0);y=m('calcaneus')-m('os_metatarsi_2');x=m('os_metatarsi_1')-m('os_metatarsi_5');n=np.cross(x,y);n=np.cross(m('os_metatarsi_1')-m('os_metatarsi_5'),m('calcaneus')-(m('os_metatarsi_1')+m('os_metatarsi_5'))/2);z=n/np.linalg.norm(n)*(1 if c=='dx' else -1);y-=z*(y@z);y/=np.linalg.norm(y);x=np.cross(y,z)*(1 if c=='dx' else -1);return m('os_naviculare'),np.stack([x,y,z])
