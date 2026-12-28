# Thorax : découpage en modules

Le squelette vient en premier : il fixe le repère, l'échelle et les insertions de tout le reste.

| Ordre | Module | Contenu | État |
|---|---|---|---|
| 1 | [`thorax_squelette`](../modules/thorax_squelette/) | Vertèbres T1 à T12, côtes, cartilages costaux, sternum | Premier modèle, niveau V2, non relu |
| 2 | `thorax_paroi` | Articulations et ligaments, muscles intercostaux, diaphragme, vaisseaux et nerfs intercostaux, vaisseaux thoraciques internes, fascias | À faire |
| 3 | `thorax_poumons` | Plèvre et récessus, lobes, segments, arbre bronchique, vaisseaux pulmonaires | À faire |
| 4 | `thorax_coeur` | Péricarde, cavités, valves, coronaires | À faire |
| 5 | `thorax_mediastin` | Gros vaisseaux, trachée, œsophage, thymus, conduit thoracique, nœuds lymphatiques, nerfs vagues, phréniques et laryngés récurrents, troncs sympathiques | À faire |

Le découpage peut changer. Les modules partagent le même sujet et le même repère, sinon l'assemblage est déclaré composite.
