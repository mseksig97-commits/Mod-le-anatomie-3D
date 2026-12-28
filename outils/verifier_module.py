#!/usr/bin/env python3
"""Contrôle la traçabilité d'un ou plusieurs modules anatomiques.

Ne juge pas l'exactitude anatomique : vérifie que chaque donnée a une origine,
un statut et une licence, et qu'aucune incertitude n'est passée sous silence.
Règles décrites dans docs/regles-de-donnees.md.
"""
import json
import re
import struct
import sys
from pathlib import Path

STATUTS = {"etabli", "extrapole", "incertain"}
NIVEAUX = ["V0", "V1", "V2", "V3", "V4"]
TYPES = {"individuel", "reference", "composite"}
LECTURES = {"texte-integral", "resume", "page"}
FIABILITES = {"elevee", "moyenne", "faible"}
REUTILISATIONS = {"libre", "attribution", "partage-identique", "non-commercial",
                  "interdite", "a-verifier"}
CHAMPS_SOURCE = ["reference", "acces", "fiabilite", "structures_concernees",
                 "donnees_exploitables", "limites", "licence"]
DOCUMENTS = ["cahier-des-charges.md", "rapports-anatomiques.md", "controle-qualite.md"]
RE_ID = re.compile(r"^[a-z0-9]+(_[a-z0-9]+)*$")
RE_DOI = re.compile(r"^10\.\d{4,9}/\S+$")
RE_DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")


def noms_glb(chemin):
    """Noms des nœuds d'un GLB qui portent un maillage."""
    donnees = chemin.read_bytes()
    if len(donnees) < 20 or donnees[:4] != b"glTF":
        raise ValueError("ce n'est pas un fichier GLB")
    longueur, genre = struct.unpack_from("<I4s", donnees, 12)
    if genre != b"JSON":
        raise ValueError("bloc JSON absent")
    gltf = json.loads(donnees[20:20 + longueur])
    return [n.get("name", "") for n in gltf.get("nodes", []) if "mesh" in n]


class Verificateur:
    def __init__(self, dossier):
        self.dossier = Path(dossier)
        self.erreurs = []

    def erreur(self, ou, message):
        self.erreurs.append(f"{ou} : {message}")

    def lire(self, nom, genre):
        try:
            contenu = json.loads((self.dossier / nom).read_text(encoding="utf-8"))
        except (OSError, ValueError) as e:
            self.erreur(nom, f"illisible ({e})")
            return genre()
        if not isinstance(contenu, genre):
            self.erreur(nom, "structure JSON inattendue")
            return genre()
        if genre is list and not all(isinstance(x, dict) for x in contenu):
            self.erreur(nom, "chaque entrée doit être un objet")
            return [x for x in contenu if isinstance(x, dict)]
        return contenu

    def indexer(self, nom, entrees):
        index = {}
        for e in entrees:
            i = e.get("id")
            if not isinstance(i, str) or not RE_ID.match(i):
                self.erreur(nom, f"identifiant invalide {i!r}")
            elif i in index:
                self.erreur(nom, f"identifiant en double {i!r}")
            else:
                index[i] = e
        return index

    def references(self, ou, ids, index, quoi):
        """Renvoie les identifiants connus et signale les autres."""
        for i in ids or []:
            if i not in index:
                self.erreur(ou, f"{quoi} inconnue {i!r}")
        return [i for i in ids or [] if i in index]

    def verifier(self):
        module = self.lire("module.json", dict)
        self.sources = self.indexer("sources.json", self.lire("sources.json", list))
        self.structures = self.indexer("structures.json", self.lire("structures.json", list))
        variations = self.indexer("variations.json", self.lire("variations.json", list))
        self.incertitudes = self.indexer("incertitudes.json", self.lire("incertitudes.json", list))
        for d in DOCUMENTS:
            if not (self.dossier / d).is_file():
                self.erreur(d, "fichier absent")

        for i, s in self.sources.items():
            self.verifier_source(i, s)
        for i, u in self.incertitudes.items():
            self.verifier_incertitude(i, u)
        for i, v in variations.items():
            self.verifier_variation(i, v)
        individus = self.verifier_module(module)
        for i, s in self.structures.items():
            self.verifier_structure(i, s, module, individus)
        self.verifier_hierarchie()
        self.verifier_melange(module)
        self.verifier_glb(module)
        return self.erreurs

    def verifier_module(self, m):
        ou = "module.json"
        for champ in ("id", "titre"):
            if not m.get(champ):
                self.erreur(ou, f"champ {champ!r} vide")
        if m.get("type_modele") not in TYPES:
            self.erreur(ou, "type_modele invalide")
        if m.get("unite") != "mm" or m.get("repere") != "LPS":
            self.erreur(ou, "l'unité doit être mm et le repère LPS")
        if m.get("type_modele") == "reference" and not m.get("population_et_methode"):
            self.erreur(ou, "un modèle de référence doit décrire sa population et sa méthode")
        if m.get("type_modele") == "composite" and not m.get("recalage"):
            self.erreur(ou, "un modèle composite doit décrire le recalage")
        individus = self.indexer(ou, m.get("individus") or [])
        for i, sujet in individus.items():
            self.references(f"individu {i}", [sujet.get("source")], self.sources, "source")
        return individus

    def verifier_source(self, i, s):
        ou = f"source {i}"
        for champ in CHAMPS_SOURCE:
            if not s.get(champ):
                self.erreur(ou, f"champ {champ!r} vide")
        if s.get("fiabilite") not in FIABILITES:
            self.erreur(ou, "fiabilite invalide")
        if s.get("lecture") not in LECTURES:
            self.erreur(ou, "lecture invalide")
        if s.get("reutilisation") not in REUTILISATIONS:
            self.erreur(ou, "reutilisation invalide")
        if s.get("doi") is not None and not RE_DOI.match(str(s["doi"])):
            self.erreur(ou, "DOI mal formé")
        if s.get("pmid") is not None and not re.fullmatch(r"\d{1,8}", str(s["pmid"])):
            self.erreur(ou, "PMID mal formé")

    def verifier_incertitude(self, i, u):
        ou = f"incertitude {i}"
        if not self.references(ou, u.get("structures"), self.structures, "structure"):
            self.erreur(ou, "aucune structure rattachée")
        for champ in ("description", "impact"):
            if not u.get(champ):
                self.erreur(ou, f"champ {champ!r} vide")
        if not isinstance(u.get("bloquante"), bool):
            self.erreur(ou, "bloquante doit valoir true ou false")
        if u.get("etat") not in {"ouverte", "levee"}:
            self.erreur(ou, "etat invalide")
        if u.get("etat") == "levee" and not u.get("resolution"):
            self.erreur(ou, "levée sans résolution")

    def verifier_variation(self, i, v):
        ou = f"variation {i}"
        if not self.references(ou, v.get("structures"), self.structures, "structure"):
            self.erreur(ou, "aucune structure rattachée")
        if not v.get("description"):
            self.erreur(ou, "description vide")
        if not self.references(ou, v.get("sources"), self.sources, "source"):
            self.erreur(ou, "aucune source")
        if v.get("frequence") and not v.get("population"):
            self.erreur(ou, "fréquence donnée sans population")

    def verifier_preuve(self, ou, donnee, structure):
        """Contrôle le statut de preuve d'une structure ou d'une mesure."""
        sources = self.references(ou, donnee.get("sources"), self.sources, "source")
        statut = donnee.get("statut")
        if statut not in STATUTS:
            self.erreur(ou, "statut invalide")
        elif statut == "etabli":
            cohortes = {self.sources[s].get("cohorte") or f"source:{s}" for s in sources}
            if len(cohortes) < 2:
                self.erreur(ou, "« etabli » exige deux sources indépendantes")
        elif statut == "extrapole":
            if not donnee.get("justification"):
                self.erreur(ou, "« extrapole » exige une justification")
        elif not any(structure in (u.get("structures") or [])
                     and u.get("etat") == "ouverte" for u in self.incertitudes.values()):
            self.erreur(ou, "« incertain » sans incertitude ouverte déclarée")
        return sources

    def verifier_structure(self, i, s, module, individus):
        ou = f"structure {i}"
        if not s.get("terme_latin"):
            self.erreur(ou, "terme latin absent")
        if s.get("ta2_id") is None and not s.get("hors_ta2"):
            self.erreur(ou, "ni identifiant TA2, ni justification hors_ta2")
        for m in s.get("mesures") or []:
            ou_m = f"{ou}, mesure {m.get('nom')!r}"
            sources = self.verifier_preuve(ou_m, m, i)
            if not m.get("nom") or not m.get("unite"):
                self.erreur(ou_m, "nom ou unité absent")
            if m.get("valeur") is None:
                if m.get("statut") != "incertain":
                    self.erreur(ou_m, "valeur absente : le statut doit être « incertain »")
            elif not sources and m.get("statut") != "extrapole":
                self.erreur(ou_m, "valeur sans source")

        if s.get("groupe") is True:
            return
        niveau = s.get("validation")
        if niveau not in NIVEAUX:
            self.erreur(ou, "niveau de validation invalide")
            return
        rang = NIVEAUX.index(niveau)

        geometrie = s.get("geometrie")
        if geometrie:
            self.verifier_geometrie(ou, geometrie, module, individus)
        if rang >= 1:
            if not self.verifier_preuve(ou, s, i):
                self.erreur(ou, f"{niveau} exige au moins une source")
        if rang >= 2 and not geometrie:
            self.erreur(ou, f"{niveau} exige une géométrie")
        if rang >= 3:
            self.verifier_relectures(ou, i, s, niveau)

    def verifier_geometrie(self, ou, g, module, individus):
        if not g.get("methode"):
            self.erreur(ou, "méthode de reconstruction absente")
        if g.get("individu") not in individus:
            self.erreur(ou, f"individu inconnu {g.get('individu')!r}")
        for i in self.references(ou, [g.get("source")], self.sources, "source"):
            droit = self.sources[i].get("reutilisation")
            if droit in {"interdite", "a-verifier"}:
                self.erreur(ou, f"géométrie issue de {i}, dont la réutilisation est « {droit} »")
            if droit == "non-commercial" and module.get("usage_commercial") is not False:
                self.erreur(ou, f"géométrie non commerciale ({i}) sans usage_commercial: false")

    def verifier_relectures(self, ou, i, s, niveau):
        relectures = [r for r in s.get("relectures") or []
                      if RE_DATE.match(str(r.get("date")))]
        roles = {r.get("role") for r in relectures}
        for role in ("anatomiste", "coordinateur-qualite"):
            if role not in roles:
                self.erreur(ou, f"{niveau} exige une relecture datée : {role}")
        if niveau == "V4" and not any(
                r.get("role") == "expert-humain" and r.get("nom") and r.get("qualite")
                for r in relectures):
            self.erreur(ou, "V4 exige un expert humain nommé, avec sa qualité et la date")
        for n, u in self.incertitudes.items():
            if (i in (u.get("structures") or []) and u.get("bloquante")
                    and u.get("etat") == "ouverte"):
                self.erreur(ou, f"{niveau} impossible : incertitude bloquante ouverte ({n})")

    def verifier_hierarchie(self):
        for i, s in self.structures.items():
            parent = s.get("parent")
            if parent is not None and parent not in self.structures:
                self.erreur(f"structure {i}", f"parent inconnu {parent!r}")
            vus = {i}
            while parent in self.structures:
                if parent in vus:
                    self.erreur(f"structure {i}", "boucle dans la hiérarchie")
                    break
                vus.add(parent)
                parent = self.structures[parent].get("parent")

    def verifier_melange(self, module):
        utilises = {s["geometrie"].get("individu") for s in self.structures.values()
                    if s.get("geometrie")}
        if len(utilises) > 1 and module.get("type_modele") == "individuel":
            self.erreur("module.json", "plusieurs individus dans un modèle « individuel » : "
                        + ", ".join(sorted(map(str, utilises))))

    def verifier_glb(self, module):
        attendus = {i for i, s in self.structures.items() if s.get("geometrie")}
        fichier = module.get("fichier_glb")
        if not fichier:
            if attendus:
                self.erreur("module.json", "structures modélisées mais fichier_glb absent")
            return
        try:
            noms = noms_glb(self.dossier / fichier)
        except (OSError, ValueError, struct.error) as e:
            self.erreur(fichier, f"GLB illisible ({e})")
            return
        for i in sorted(attendus - set(noms)):
            self.erreur(fichier, f"objet absent pour la structure {i}")
        for n in sorted(set(noms) - attendus):
            self.erreur(fichier, f"objet {n!r} sans structure modélisée correspondante")
        for n in sorted({n for n in noms if noms.count(n) > 1}):
            self.erreur(fichier, f"plusieurs objets nommés {n!r}")


def main(arguments):
    if not arguments:
        print("Usage : verifier_module.py <dossier de module> [...]", file=sys.stderr)
        return 2
    echec = False
    for dossier in arguments:
        erreurs = Verificateur(dossier).verifier()
        echec = echec or bool(erreurs)
        print(f"{dossier} : " + (f"{len(erreurs)} erreur(s)" if erreurs else "conforme"))
        for e in erreurs:
            print(f"  - {e}")
    return int(echec)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
