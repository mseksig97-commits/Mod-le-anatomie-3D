"""Données fictives : aucune valeur de ce fichier n'est une donnée anatomique."""
import json
import shutil
import struct
import sys
import tempfile
import unittest
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RACINE / "outils"))
from verifier_module import Verificateur  # noqa: E402


def source(i, **k):
    return {"id": i, "reference": "Fictive", "acces": "https://example.org", "doi": None,
            "pmid": None, "lecture": "page", "fiabilite": "faible",
            "structures_concernees": ["x"], "donnees_exploitables": "x", "limites": "x",
            "licence": "x", "reutilisation": "attribution", "cohorte": None, **k}


class TestVerificateur(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.d = Path(self.tmp.name) / "m"
        shutil.copytree(RACINE / "gabarits/module", self.d)
        self.module = json.loads((self.d / "module.json").read_text())
        self.module.update(id="m", titre="Fictif", fichier_glb="modele/m.glb",
                           individus=[{"id": "a", "source": "s1"}, {"id": "b", "source": "s2"}])
        self.sources = [source("s1"), source("s2")]
        relectures = [{"role": r, "date": "2026-01-01"}
                      for r in ("anatomiste", "coordinateur-qualite")]
        self.s = {"id": "x_dx", "terme_latin": "X", "ta2_id": 1, "parent": "g",
                  "statut": "etabli", "sources": ["s1", "s2"],
                  "mesures": [{"nom": "l", "valeur": 1, "unite": "mm", "statut": "etabli",
                               "sources": ["s1", "s2"]}],
                  "geometrie": {"source": "s1", "individu": "a", "methode": "x"},
                  "validation": "V3", "relectures": relectures}
        self.structures = [{"id": "g", "terme_latin": "G", "ta2_id": 2, "groupe": True}, self.s]
        self.incertitudes, self.variations = [], []
        self.noms = ["x_dx"]

    def erreurs(self):
        for nom in ("module", "sources", "structures", "incertitudes", "variations"):
            (self.d / f"{nom}.json").write_text(json.dumps(getattr(self, nom)))
        j = json.dumps({"nodes": [{"name": n, "mesh": 0} for n in self.noms]}).encode()
        j += b" " * (-len(j) % 4)
        (self.d / "modele/m.glb").write_bytes(
            struct.pack("<4sII", b"glTF", 2, 20 + len(j)) + struct.pack("<I4s", len(j), b"JSON") + j)
        return Verificateur(self.d).verifier()

    def refuse(self, extrait):
        e = self.erreurs()
        self.assertTrue(any(extrait in x for x in e), e)

    def incertitude(self, **k):
        return {"id": "u", "structures": ["x_dx"], "description": "x", "impact": "x",
                "bloquante": True, "etat": "ouverte", **k}

    def test_module_complet_conforme(self):
        self.assertEqual(self.erreurs(), [])

    def test_gabarit_vide_ne_manque_que_d_identite(self):
        e = Verificateur(RACINE / "gabarits/module").verifier()
        self.assertEqual(len(e), 2, e)

    def test_meme_cohorte_non_independante(self):
        for s in self.sources:
            s["cohorte"] = "c"
        self.refuse("deux sources indépendantes")

    def test_mesure_sans_source(self):
        self.s["mesures"][0].update(statut="incertain", sources=[])
        self.incertitudes = [self.incertitude(bloquante=False)]
        self.refuse("valeur sans source")

    def test_mesure_d_un_groupe_controlee(self):
        self.structures[0]["mesures"] = [{"nom": "l", "valeur": 1, "unite": "mm",
                                          "statut": "etabli", "sources": ["s1"]}]
        self.refuse("deux sources indépendantes")

    def test_source_incomplete(self):
        self.sources[0]["licence"] = ""
        self.refuse("'licence' vide")

    def test_source_inconnue(self):
        self.s["sources"].append("fantome")
        self.refuse("source inconnue 'fantome'")

    def test_incertain_non_declare(self):
        self.s["statut"] = "incertain"
        self.refuse("sans incertitude ouverte")

    def test_incertitude_bloquante(self):
        self.incertitudes = [self.incertitude()]
        self.refuse("incertitude bloquante ouverte")

    def test_incertitude_levee(self):
        self.incertitudes = [self.incertitude(etat="levee", resolution="x")]
        self.assertEqual(self.erreurs(), [])

    def test_melange_d_individus(self):
        self.structures.append({**self.s, "id": "y_dx",
                                "geometrie": {"source": "s2", "individu": "b", "methode": "x"}})
        self.noms.append("y_dx")
        self.refuse("plusieurs individus")
        self.module.update(type_modele="composite", recalage="x")
        self.assertEqual(self.erreurs(), [])

    def test_licences(self):
        self.sources[0]["reutilisation"] = "a-verifier"
        self.refuse("a-verifier")
        self.sources[0]["reutilisation"] = "non-commercial"
        self.refuse("usage_commercial")
        self.module["usage_commercial"] = False
        self.assertEqual(self.erreurs(), [])

    def test_v4_exige_un_humain(self):
        self.s["validation"] = "V4"
        self.refuse("expert humain")
        self.s["relectures"].append({"role": "expert-humain", "date": "2026-01-01",
                                     "nom": "Fictif", "qualite": "Fictive"})
        self.assertEqual(self.erreurs(), [])

    def test_relecture_absente(self):
        self.s["relectures"].pop()
        self.refuse("coordinateur-qualite")

    def test_boucle(self):
        self.structures[0]["parent"] = "x_dx"
        self.refuse("boucle")

    def test_noms_glb(self):
        self.noms = ["Cube"]
        self.refuse("objet absent")
        self.refuse("'Cube' sans structure")

    def test_frequence_sans_population(self):
        self.variations = [{"id": "v", "structures": ["x_dx"], "description": "x",
                            "frequence": "1 %", "sources": ["s1"]}]
        self.refuse("sans population")


if __name__ == "__main__":
    unittest.main()
