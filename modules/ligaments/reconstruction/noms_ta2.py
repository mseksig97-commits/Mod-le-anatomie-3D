"""Correspondance entre les noms de construction et les termes officiels de la TA2 (partie 2, errata 2.07).

officiel(b) renvoie (identifiant corrigé, numéro TA2 ou None, note). Un ligament répété (étage, côte, doigt, os)
porte le numéro du terme collectif de la TA2, comme les côtes et les vertèbres des autres modules.
"""
import re
P='ligamentum_'
# expression au début du nom : (remplacement, numéro)
T=[
('chorda_obliqua$',None,1762),('fasciculi_longitudinales_ligamenti_cruciformis_atlantis','fasciculi_longitudinales_ligamenti_cruciformis',1700),
('membrana_atlantoaxialis_anterior',None,1672),('membrana_atlantoaxialis_posterior',None,1673),
('membrana_atlantooccipitalis_anterior',None,1631),('membrana_atlantooccipitalis_posterior',None,1633),
('membrana_interossea_antebrachii',None,1761),('membrana_interossea_cruris',None,1867),('membrana_obturatoria',None,1848),
('membrana_tectoria$','membrana_tectoria_columnae_vertebralis_cervicalis',1704),
('retinaculum_patellae_mediale','retinaculum_mediale_patellae',2623),('retinaculum_patellae_laterale','retinaculum_laterale_patellae',2624)]
L='''collaterale_tibiale_pars_profunda 1898;meniscofemorale_anterius 1886;meniscofemorale_posterius 1887;transversum_genus 1889
meniscotibiale_laterale 1901;meniscotibiale_mediale 1902;patellofemorale_mediale 1903;meniscopatellare_mediale>meniscopatellare 1904;patellotibiale_mediale>patellotibiale 1905
radiolunatum_breve 1792;radioscapholunatum 1793;ulnocapitatum 1796;ulnotriquetrum 1798;scaphotriquetrum_dorsale 1807
scaphotrapeziotrapezoideum 1809;triquetrohamatum 1813;pisotriquetrum 1814;scapholunatum_interosseum 1819;trapeziotrapezoideum_interosseum 1820
capitohamatum_interosseum 1821;trapezoideocapitatum_interosseum 1822;lunotriquetrum_interosseum 1823;metacarpale_interosseum>metacarpeum_interosseum 1834
acromioclaviculare 1745;alare 1695;annulare_radii>anulare_radii 1778;apicis_dentis 1697;atlantooccipitale_laterale 1634
bifurcatum_pars_calcaneocuboidea>calcaneocuboideum 1933;bifurcatum_pars_calcaneonavicularis>calcaneonaviculare 1932
calcaneocuboideum_dorsale 1939;calcaneocuboideum_plantare 1940;calcaneofibulare 1921;calcaneonaviculare_plantare 1937
capitis_costae_radiatum>radiatum_capitis_costae 1722;capitis_femoris 1882;capitis_fibulae_anterius>anterius_capitis_fibulae 1910
capitis_fibulae_posterius>posterius_capitis_fibulae 1911;capitohamatum_palmare 1815;carpi_radiatum>radiatum_carpi 1805
carpometacarpale_dorsale>carpometacarpeum_dorsale 1828;carpometacarpale_palmare>carpometacarpeum_palmare 1829
collaterale_carpi_radiale>collaterale_radiale_carpi 1801;collaterale_carpi_ulnare>collaterale_ulnare_carpi 1800
collaterale_fibulare 1895;collaterale_tibiale 1896;collaterale_radiale$>collaterale_radiale_cubiti 1777;collaterale_ulnare_pars>collaterale_ulnare_cubiti_pars 1776
collaterale_mediale_pars_tibiocalcanea>calcaneotibiale 1915;collaterale_mediale_pars_tibionavicularis>tibionaviculare 1914
collaterale_mediale_pars_tibiotalaris_anterior>talotibiale_anterius 1916;collaterale_mediale_pars_tibiotalaris_posterior>talotibiale_posterius 1917
collaterale_interphalangeum(?=.*(pedis|hallucis))>interphalangeum_collaterale 1972;collaterale_interphalangeum>interphalangeum_collaterale 1843
collaterale_metacarpophalangeum>metacarpophalangeum_collaterale 1836;collaterale_metatarsophalangeum>metatarsophalangeum_collaterale 1965
conoideum 1749;coracoacromiale 1740;coracohumerale 1770;costoclaviculare 1756;costotransversarium_laterale 1727;costotransversarium_superius 1726
costotransversarium 1725;costoxiphoideum>xiphochondrale 1734;cruciatum_anterius 1890;cruciatum_posterius 1891
cuboideonaviculare_dorsale 1949;cuboideonaviculare_plantare 1950;cuneocuboideum_dorsale 1946;cuneocuboideum_plantare 1947
cuneometatarsale_interosseum>cuneometatarseum_interosseum 1958;cuneonaviculare_dorsale 1942;cuneonaviculare_plantare 1943;flavum 1675
glenohumerale_superius 1767;glenohumerale_medium 1768;glenohumerale_inferius 1769;iliofemorale_pars_transversa 1876;iliofemorale_pars_descendens 1877
iliolumbale 1853;inguinale 2365;interclaviculare 1757;intercuneiforme_dorsale 1953;intercuneiforme_plantare 1954;interspinale 1674
intertransversarium 1676;ischiofemorale 1878;laterale_articulationis_temporomandibularis>temporomandibulare_laterale 1624
longitudinale_anterius 1679;longitudinale_posterius 1680;lumbocostale 1728;lunotriquetrum_palmare 1817
metacarpale_dorsale>metacarpeum_dorsale 1832;metacarpale_palmare>metacarpeum_palmare 1833;metacarpale_transversum>metacarpeum_transversum 1838
metatarsale_dorsale>metatarseum_dorsale 1961;metatarsale_plantare>metatarseum_plantare 1962;metatarsale_transversum>metatarseum_transversum 1967
nuchae 1678;palmare_interphalangeum>interphalangeum_palmare 1844;palmare_metacarpophalangeum>metacarpophalangeum_palmare 1837
patellae 2622;pisohamatum 1825;pisometacarpeum 1826;plantare_interphalangeum>interphalangeum_plantare 1973;plantare_longum 1934
plantare_metatarsophalangeum>metatarsophalangeum_plantare 1966;popliteum_arcuatum 1900;popliteum_obliquum 1899
pubicum_inferius 1858;pubicum_superius 1857;pubofemorale 1879;quadratum 1779;radiocarpale_dorsale>radiocarpeum_dorsale 1787
radiocarpale_palmare>radiocarpeum_palmare 1788;radioulnare_dorsale 1784;radioulnare_palmare 1785
sacrococcygeum_anterius 1691;sacrococcygeum_laterale 1692;sacrococcygeum_posterius_superficiale 1689
sacroiliacum_anterius 1862;sacroiliacum_interosseum 1863;sacroiliacum_posterius 1864;sacrospinale 1852;sacrotuberale 1850
sphenomandibulare 1568;sternoclaviculare_anterius 1754;sternoclaviculare_posterius 1755;sternocostale_radiatum>sternochondrale_radiatum 1732
supraspinale 1677;talocalcaneum_interosseum 1928;talocalcaneum_laterale 1925;talocalcaneum_mediale 1926;talocalcaneum_posterius 1927
talofibulare_anterius 1919;talofibulare_posterius 1920;talonaviculare 1936;tarsometatarsale_dorsale>tarsometatarseum_dorsale 1956
tarsometatarsale_plantare>tarsometatarseum_plantare 1957;tibiofibulare_anterius 1869;tibiofibulare_posterius 1870
transversum_acetabuli 1881;transversum_atlantis 1703;transversum_humeri 1771;transversum_scapulae_inferius>transversum_inferius_scapulae 1742
transversum_scapulae_superius>transversum_superius_scapulae 1741;trapezoideocapitatum_palmare 1816;trapezoideum 1748;ulnocarpale_palmare>ulnolunatum 1797'''
for x in L.replace('\n',';').split(';'):
    a,n=x.rsplit(' ',1);a,_,r=a.partition('>');T.append((P+a,P+r if r else None,int(n)))
# petits ligaments du carpe que la TA2 ne nomme pas un par un
SANS={'dorsale':('Ligamenta intercarpea dorsalia',1806),'palmare':('Ligamenta intercarpea palmaria',1808)}
OS=dict(ca='os capitatum',ha='os hamatum',td='os trapezoideum',tm='os trapezium',c1='os cuneiforme mediale',c2='os cuneiforme intermedium',c3='os cuneiforme laterale',cu='os cuboideum')
def officiel(b):
    m=re.match(P+r'(capitohamatum|lunotriquetrum|scapholunatum|trapeziotrapezoideum|trapezoideocapitatum)_(dorsale|palmare)$',b)
    if m and not(m[1] in('capitohamatum','lunotriquetrum','trapezoideocapitatum') and m[2]=='palmare'):
        g,n=SANS[m[2]];return b,None,f'Non nommé individuellement dans la TA2 ; relève du terme collectif {g} ({n}).'
    if b.startswith(P+'carpometacarpale_pollicis'):return b.replace('metacarpale','metacarpeum'),None,'La TA2 nomme l’articulation carpométacarpienne du pouce (1830), mais pas ses ligaments.'
    if b=='retinaculum_musculorum_flexorum_manus':return 'retinaculum_flexorium_carpi',2550,None
    for a,r,n in T:
        m=re.match(a+r'(?=_|$)' if not a.endswith(('$',')')) else a,b)
        if m:return (r+b[m.end():] if r else b),n,None
    raise KeyError(b)
