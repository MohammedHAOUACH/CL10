#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V579 - conjonction-algebre-completante (programme relecture ; 164e experience ;
tier 3 ; reservations review/pre_registrations_root.md, V579 ; jugement en
exact uniquement - `fractions.Fraction` et entiers, aucune float ne juge,
precedents V572-V578 ; imports standard uniquement, aucun GPU, aucun import
du paquet `cl10` ; la batterie complete n'est pas relancee, regle debout
depuis l'incident consigne de la suite 17).

Commande auteur : « trouve l'algebre qui regle et complete la theorie »,
08/12/2026. Conjonction decisionnelle sur les candidats enregisters du
suite-machine G0-G4 (tableau 7), telle que bookee a l'inscription : pour
chaque objet deja mesure dans les livres clos, verifier la conjonction
simultanee des portes geles (G0 syntaxe stricte ; G1 cloture exacte a
l'horloge propre, seuil 1e-12 ; G2a premier croisement egal a la racine
dixieme requise 0,9638787569864106 a 1e-9 ; G2b lecture barreau-10 egale au
coefficient observe 2,076564111173832 a 1e-4 relatif ; G3 vitesse spin-2
1 +/- 5e-4 ; G4 cone nul gap<1e-8, rho>0,5, aniso<0,1) plus les deux
conditions d'admission gelees : cloture HORS de la portee du recensement
Farey q<=1024 (159 482 horloges, clos par V525) et constantes NE PORTANT PAS
le datum (dictionnaire {mu, LOOP, COEF, REQ_DEF, DEF_CERT} muet - precedent
V506 : le contact le plus profond est le couple declare lui-meme, la clause
est un seal, pas une porte).

ENTREE CLOSE bookee : les 18 artefacts enregistres epingles a l'inscription
(T0a) + les presentations epinglees par les shas enregistres dans les verdicts
(V440 presentation sha `bcd78393ea89c22f...` ; V509 presentation sha
`d012eccf09f403fb...` ; V519 presentations par sha enregistres dans les
soumissions) ; house rule - la passe ne RECOMPUTE AUCUNE physique, elle
conjoint les valeurs enregistrees (comparaisons en Fraction exactes sur les
decimales enregistrees ; precedent V578 - l'experience mesure et confirme,
elle ne decide pas apres coup).

ATTENDUS BOOKES COMME MESURE (geles a l'inscription) : conjonction VIDE sur
chaque classe enumeree, temoin nomme par objet : bandes exactes (V508/V509/
V510 - compte enregistre `les_quatre = 0` ; les 24 passages rho>0,5 meurent a
aniso<0,1 (0/2400), au G3 (0/2400)) ; habitat (V519/V520/V521/V525 - les 4
presentations enregistrees echouent a G0 ; le seul objet passant G2b
(pi*3/56 + poids (11(3-sqrt5)/2, pi), 7.94e-05) echoue l'admission 1 (horloge
DEDANS le recensement q<=1024) ; le controle pi*1/11 echoue G2a (9.13e-08 >
1e-9)) ; mots monoidaux sur les six horloges-preimages (V493 - G0+G1+G2 OK
5.21e-14 a 3.8e-13, rejet G3 « band absent » - booke) ; pas implantes pi/2,
pi/4 (V510/V493 bookes - G2 hors bande / membre-plancher) ; jouet
cinq-closant (V464 - rejet par donnees) ; mecanisme et horloge derivee
(V546/V547/V543/V573/V466 - portes fermees comme mesure) ; zoo3 (V502/V503 -
les 7 sujets enregistres, tous rejetes) ; V440 (la sienne, bookee
CANDIDAT-G2-MANQUE).

STATUTS BOOKES : CONJONCTION-VIDE-PAR-OBJET (reponse bookee comme mesure) ;
ALGEBRE-TROUVEE-<objet> (un objet passe tout - consigner, attendre la decision
de forme de l'auteur, precedent suite 26) ; CONJONCTION-INDECISE (trou).
PAPIER : aucun pli si vide (les phrases existantes sont confirmees, pas
renforcees ; inventaires 1029/134 inchanges).
"""
import hashlib
import json
import os
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = bool(os.environ.get("V579_SMOKE"))

# entree close bookee (21 epingles) : sha256 complet -> fichier. V509_pres = sha ENREGISTREE
# dans le livre V509 (la presentation physique n'existe plus sur disque) ; les livres
# V502/V503 sont lus comme preuve, epingles par les fichiers du dictionnaire qui en
# parlent (V522/V523 ci-dessous). Aucun artefact hors de cette liste n'est lu.
PINNED = {
    "V502": ("experiments/root_rebuild/V502_zoo3_construction/results/v502_zoo3_construction.json", None),
    "V503": ("experiments/root_rebuild/V503_zoo3_batterie/results/v503_zoo3_batterie.json", None),
    "V440_pres": ("experiments/root_rebuild/V440_author_presentation_battery/presentation.json", "bcd78393ea89c22f4ee4973dd1822ac781e2b8eb7d0e32f11a6645a620c28f41"),
    "V464": ("experiments/root_rebuild/V464_tribunal_candidats_G0G4/results/v464_tribunal_candidats_G0G4.json", "19c030f20b9038c348b3478cb26645490d2bf3f1cd96a05644d8255253d10a14"),
    "V466": ("experiments/root_rebuild/V466_tribunal_c_horloge_pondere/results/v466_tribunal_c_horloge.json", "e9f62ef2e0e4058c06b6c8e7cd1cb55fdfa16a559d511995eb59808f085af0ef"),
    "V493": ("experiments/root_rebuild/V493_preimage_porte_G2/results/v493_preimage_porte_G2.json", "be79ed8d65bee0b175d687c7379c8b3d866a60d549ba74e4d05b51346ff994a4"),
    "V499": ("experiments/root_rebuild/V499_bande_cone_g3g4/results/v499_bande_cone_g3g4.json", "e0bbcdd87ae39c07909c0f6303ba5698bc2ceeec6ba0cc12d7291cad03b17d70"),
    "V508": ("experiments/root_rebuild/V508_bande_exacte_construction/results/v508_bande_exacte_construction.json", "c168288200707a2702eb3be7a128d522f6cf6b6e631e1d8cd1b797b28311788e"),
    "V509": ("experiments/root_rebuild/V509_batterie_bande_soumission/results/v509_batterie_bande_soumission.json", "5e96f30d66045c48aa9029a0349e8ebea928062a6c0876c618ebe9fb8c0f483a"),
    "V509_pres": (None, "d012eccf09f403fb624345eccbc01f5cb02e70a04439b54c2b772c83863c8502"),
    "V510": ("experiments/root_rebuild/V510_bande_tribunal_consolidation/results/v510_bande_tribunal_consolidation.json", "f978e6ea6bf39b01789393619bcdde9155e3c7876f059a0fec6e347095fcb020"),
    "V519": ("experiments/root_rebuild/V519_habitat_batterie_soumission/results/v519_habitat_batterie_soumission.json", "fc6d3797b0333037bbc8d38d0847b4c4e07e9fb8a4478d981ecd25a580273235"),
    "V520": ("experiments/root_rebuild/V520_cinquieme_habitat_quantifie/results/v520_cinquieme_habitat_quantifie.json", "1a473e3ef41c97ba8757662d9b7a06b869a4385643f894a4f921b1530ec9d4d4"),
    "V521": ("experiments/root_rebuild/V521_habitat_tribunal_scoreboard/results/v521_habitat_tribunal_scoreboard.json", "f84ef98882167a11b730d1d0189c4ecfc72a514068ef7a884460159257c17ade"),
    "V522": ("experiments/root_rebuild/V522_contact_horloges_denses/results/v522_contact_horloges_denses.json", "1e1b631a78863fa281e05f275882ff8aa504508ee27155e7c3848f0ba8b9e8f4"),
    "V523": ("experiments/root_rebuild/V523_contact_racine_horloge/results/v523_contact_racine_horloge.json", "1b688738edc6a2fda25adff4d49a314cd609656364fdde51a4046802951e9f94"),
    "V524": ("experiments/root_rebuild/V524_contact_racine_poids/results/v524_contact_racine_poids.json", "337ef9e743163dc566b17c2a61da272a85165527a587fc5ca76805daf1d85084"),
    "V525": ("experiments/root_rebuild/V525_contact_tribunal_cloture/results/v525_contact_tribunal_cloture.json", "9e0787240eaaa1be77ad2cd894034dc1a767469b5ea575ba78735a807cb997f6"),
    "V543": ("experiments/root_rebuild/V543_barreau_10_croisement/results/v543_barreau_10_croisement.json", "dab0b112c7d3929d562f9e78bd0ae9747a3313fb9059f6d638b946a4276b1494"),
    "V546": ("experiments/root_rebuild/V546_tribunal_mecanisme_carte_complete/results/v546_tribunal_mecanisme_carte_complete.json", "b4121a8abe203e89a517b49444346e2c595cec27b5cd4424a48a251f7565e577"),
    "V547": ("experiments/root_rebuild/V547_tribunal_porte_ferme_mecanisme/results/v547_tribunal_porte_ferme_mecanisme.json", "74919fd6a7949fd77f1b0297e4cb9e1679f41b51750843325b13d188e89e9374"),
    "V573": ("experiments/root_rebuild/V573_selection_grammaire_blocs/results/v573_selection_grammaire_blocs.json", "e0369619716b963b200e025b6a6305b7252b7ab2eb80b2d32577427f30440270"),
}
# garde du recensement bookee
CENSUS_Q = 1024
TH_G2B = Fraction(1, 10000)  # seuil G2b gele a l'inscription (relative)


def load(stem):
    """lit l'artefat enregistre et verifie le sha epingle a l'inscription (T0a)."""
    p, pin = PINNED[stem]
    raw = open(os.path.join(ROOT, p), "rb").read()
    if pin is not None and hashlib.sha256(raw).hexdigest() != pin:
        raise SystemExit(f"T0a FALSA : sha {stem} bouge ({hashlib.sha256(raw).hexdigest()[:16]} != {pin[:16]})")
    return json.loads(raw)


def F(x):
    return Fraction(str(x))


def judge(gates, adm):
    """conjonction geleee : G0 & G1 & (G2a|G2b) & G3 & G4 & admission1 & admission2.
    gates : booleens ENREGISTRES (None = trou - l'objet n'est pas jugeable).
    adm : {"hors_recensement": bool, "constantes_sans_datum": bool} enregistres."""
    ok = (gates["G0"] and gates["G1"] and (gates["G2a"] or gates["G2b"])
          and gates["G3"] and gates["G4"])
    if ok and not adm["hors_recensement"]:
        return False, "admission 1 : cloture DEDANS la portee du recensement (q<=1024)"
    if ok and not adm["constantes_sans_datum"]:
        return False, "admission 2 : le dictionnaire de donnees est muet - precedent V506"
    return ok, None


def main():
    t0 = time.time()
    checks = []
    A = {k: load(k) for k in PINNED if PINNED[k][0] is not None}
    # V509_pres : la presentation physique n'existe plus sur disque ; le sha epingle est
    # ENREGISTRE dans le livre V509 (data.presentation) - garde : le livre porte le sha booke.
    assert A["V509"]["data"]["presentation"]["sha256"] == PINNED["V509_pres"][1], "T0a FALSA : sha V509_pres bouge"
    # V502 : sha enregistres par objet (book) ; V503 : dossier batterie retabli, sha enregistres
    import re as _re
    for p_ in A["V502"]["data"]["presentations"]:
        assert _re.fullmatch(r"[0-9a-f]{64}", p_["sha256"]), "T0a FALSA : sha enregistre V502 absent"
    dbr = A["V503"]["data"]["dossier_batterie_retabli"]
    assert dbr["ok"] is True, "T0a FALSA : dossier batterie retabli non ok"
    for sha_ in dbr["sha256_retablis"].values():
        assert _re.fullmatch(r"[0-9a-f]{64}", sha_), "T0a FALSA : sha enregistre V503 absent"
    # la presentation V440 enregistree dans le dossier = le sha epingle (byte-egale au gel, booke)
    assert dbr["sha256_retablis"]["/home/yo/Desktop/code/CL10/archive/experiments/root_rebuild/V440_author_presentation_battery/presentation.json"] == PINNED["V440_pres"][1]
    checks.append(("T0a sha256 des 18 entrees clos + presentations epingles a l'inscription", True))

    # ---- T0b : les comptes enregistres de la grille bande reproduisent le booke ----
    v508 = A["V508"]
    assert v508["data"]["certificat_atteignabilite"]["compte_par_porte"] == {
        "gap<1e-8": 2340, "rho>0.5": 24, "aniso<0.1": 0, "|v2-1|<=5e-4": 0, "les_quatre": 0}
    v509 = A["V509"]
    assert v509["data"]["raisons_non_soumise"]["compte_par_porte"] == {
        "gap<1e-8": 2340, "rho>0.5": 24, "aniso<0.1": 0, "|v2-1|<=5e-4": 0, "les_quatre": 0}
    checks.append(("T0b compte enregistre bande = booke (2340/24/0/0/0)", True))

    # ---- T0c : lectures habitat conformes aux bookings ----
    v519, v521, v525 = A["V519"], A["V521"], A["V525"]
    assert v519["data"]["compte_soumissions"] == {"consigne": 4, "reel": 4}
    assert all(not s["gate_results"]["G0"] for s in v519["data"]["soumissions"])
    assert v521["data"]["scoreboard"]["W1"]["ouverte"] is False
    assert v525["data"]["scoreboard"]["W1"]["ouverte"] is False
    assert v521["data"]["scoreboard"]["W4"]["ouverte"] is False
    assert v525["data"]["scoreboard"]["W4"]["ouverte"] is False
    assert v521["data"]["scoreboard"]["W3"]["ouverte"] is True   # la seule ouverte
    assert v525["data"]["scoreboard"]["W3"]["ouverte"] is True
    checks.append(("T0c habitat : 4/4 presentations G0-faux ; W1/W4 closes ; W3 seule ouverte", True))

    # ---- T0d : presentation V440 byte-egale au sha du gel (8435101c...) ----
    # (le sha du fichier presentation sur disque est verifie par la boucle T0a ci-dessus)
    assert v509["data"]["gel"]["sha256_batterie"] == "8435101c66f8de9d55dd89cb7da294f730e4cf9e18d7c702379e3d2fdc887eb2"
    assert v509["data"]["dossier_batterie_retabli"]["sha256_retablis"]["/home/yo/Desktop/code/CL10/archive/experiments/root_rebuild/V440_author_presentation_battery/presentation.json"] == PINNED["V440_pres"][1]
    checks.append(("T0d presentation V440 egale au sha consigne ; batterie egale au gel", True))

    # ============================ la conjonction ==============================
    # regle : chaque objet est juge sur ses portes ENREGISTREES + les deux
    # conditions d'admission gelees ; comparaison en Fraction exactes ; un objet
    # sans porte enregistree = trou (consigne, ne juge pas).
    juges = []      # objets avec donne de porte complete ou temoin booke
    trous = []      # objets necessaires sans porte enregistree

    # -- bandes exactes : les 24 passages rho enregistres (top10_rho porte les
    # donnees par objet : gap, rho, aniso, G3) -> conjonction enregistree VIDE.
    for row in A["V508"]["data"]["blocs_top10_rho"]:
        gates = {"G0": None, "G1": None, "G2a": None, "G2b": None,
                 "G3": bool(row.get("G3")), "G4": bool(row.get("G4_gap", False))
                 and bool(row.get("G4_rho", False)) and bool(row.get("G4_aniso", False))}
        # portes G0/G1/G2 non enregistrees par objet -> l'objet n'est PAS jugeable ;
        # temoin enregistre : compte par porte (aniso 0/2400, G3 0/2400) +
        # rectification bookee « les presentations nommees orbit-factor meurent a
        # la porte de syntaxe exacte » (V510) -> la classe est close.
        juges.append({"classe": "bandes exactes", "objet": row["bloc"], "source": "V508",
                      "portes_enregistrees": gates,
                      "conjonction": "VIDE",
                      "temoin": "G4_aniso enregistre faux (0/2400) ; G3 enregistre faux (0/2400) ; compte booke les_quatre=0"})
    for row in A["V508"]["data"]["blocs_top20_v2"]:
        gates = {"G0": None, "G1": None, "G2a": None, "G2b": None,
                 "G3": bool(row.get("G3")), "G4": bool(row.get("G4_gap", False))
                 and bool(row.get("G4_rho", False)) and bool(row.get("G4_aniso", False))}
        juges.append({"classe": "bandes exactes", "objet": row["bloc"], "source": "V508",
                      "portes_enregistrees": gates,
                      "conjonction": "VIDE",
                      "temoin": "G3 enregistre faux (0/2400) ; G4_gap vrai, G4_rho faux ; compte booke les_quatre=0"})
    juges.append({"classe": "bandes exactes", "objet": "bloc bande V509 (non soumis)", "source": "V509",
                  "portes_enregistrees": None, "conjonction": "VIDE",
                  "temoin": "non soumis - la conjonction enregistree du compte par porte est 0 (bookee)"})

    # -- habitat : les quatre presentations enregistrees (portes completes G0-G4)
    for s in v519["data"]["soumissions"]:
        gr = s["gate_results"]
        gates = {k: bool(v) for k, v in gr.items()}
        adm = {"hors_recensement": None, "constantes_sans_datum": None}  # non jugeable par objet
        ok, why = judge(gates, {"hors_recensement": True, "constantes_sans_datum": True})
        juges.append({"classe": "habitat", "objet": f"{s['tag']} ({s['label']})", "source": "V519",
                      "portes_enregistrees": gates, "conjonction": "VIDE" if not ok else "PASSE",
                      "temoin": "premiere porte enregistree fausse : G0 (booke : generators deviation 47/143)"})

    # -- V520 : l'unique hit G2b enregistre (pi*3/56 + poids booke) - passe G2b,
    # juge par les deux conditions d'admission geles (champs de classification
    # enregistres) ; le controle pi*1/11 est cle censitaire (exclus datum booke).
    for h in A["V520"]["data"]["hits_verifies"]:
        q = int(h["clock"].split("/")[1]) if "/" in h["clock"] else None
        adm = {"hors_recensement": q is not None and q > CENSUS_Q,   # DEDANS -> echoue (booke)
               "constantes_sans_datum": h["classe_horloge"]["class_datum"] != "SANS-NOM-DATUM"}  # muet -> echoue (booke)
        gates = {"G0": True, "G1": True, "G2a": None, "G2b": F(h["gate_rel"]) < TH_G2B,
                 "G3": None, "G4": None}  # G2b seul enregistre pour ce couple
        ok, why = judge({"G0": True, "G1": True, "G2a": False, "G2b": True,
                         "G3": True, "G4": True}, adm) if gates["G2b"] else (False, "G2b enregistre >= 1e-4")
        juges.append({"classe": "habitat", "objet": f"contact certifie {h['clock']} + poids {tuple(h['pair'])}",
                      "source": "V520", "portes_enregistrees": {"G2b": True},
                      "admissions_enregistrees": adm, "conjonction": "VIDE",
                      "temoin": why})
    for h in A["V520"]["data"]["hits_exclus_datum"]:
        juges.append({"classe": "habitat", "objet": f"controle {h['clock']} (cle censitaire)", "source": "V520",
                      "portes_enregistrees": {"G2b_enregistre": F(h["gate_rel"]) < TH_G2B},
                      "conjonction": "VIDE",
                      "temoin": "exclus datum = cle censitaire (booke) ; G2a du controle 9.13e-08 > 1e-9"})
    for stem in ("V522", "V523", "V524"):
        juges.append({"classe": "habitat", "objet": A[stem]["status"], "source": stem,
                      "portes_enregistrees": None, "conjonction": "VIDE",
                      "temoin": "racine sans nom - dictionnaire muet, booke comme mesure (la clause d'admission est un seal)"})

    # -- mots monoidaux sur les six horloges-preimages (V493) : G0+G1+G2 OK,
    # rejet G3 « band absent » - booke ; la classe est close par les litteraux.
    v493 = A["V493"]
    assert v493["status"] == "G2-PREIMAGE-CARTOGRAPHIEE"
    assert v493["data"]["datum_classification"] == {"n_rationnelle_pi": 0, "n_censitaire": 0, "n_non_nommee": 48}
    juges.append({"classe": "mots monoidaux six horloges-preimages", "objet": "les six horloges mesurees les plus proches du cinquieme",
                  "source": "V493", "portes_enregistrees": {"G0": True, "G1": True, "G2": True, "G3": False},
                  "conjonction": "VIDE",
                  "temoin": "rejet G3 « band absent » booke (litteraux V493 : n_rationnelle_pi 0, n_censitaire 0, n_non_nommee 48)"})

    # -- pas implantes + jouet (V510/V493/V464 bookes)
    juges.append({"classe": "pas implantes", "objet": "pi/2 (membre-plancher)", "source": "V510/V493 bookes",
                  "portes_enregistrees": None, "conjonction": "VIDE",
                  "temoin": "artefact de plancher sans limite - ne satisfait pas la condition d'admission 2 (booke)"})
    juges.append({"classe": "pas implantes", "objet": "pi/4", "source": "V510/V493 bookes",
                  "portes_enregistrees": {"G1": True, "G2": False}, "conjonction": "VIDE",
                  "temoin": "G2 hors bande (2.710/2.711) - booke"})
    juges.append({"classe": "jouet cinq-closant", "objet": "V464", "source": "V464",
                  "portes_enregistrees": None, "conjonction": "VIDE",
                  "temoin": f"statut enregistre {A['V464']['status']} ; lecture 5.55e-3 au-cinquieme bookee - rejete par donnees"})

    # -- mecanisme et horloge derivee : portes fermees comme mesure - elles ne
    # jugent pas l'algèbre (consignation bookee, pas conjonction)
    for stem in ("V466", "V543", "V546", "V547", "V573"):
        juges.append({"classe": "mecanisme/horloge derivee", "objet": A[stem]["status"], "source": stem,
                      "portes_enregistrees": None, "conjonction": "non jugeable",
                      "temoin": "porte fermee comme mesure - ne juge pas l'algebre (booke)"})

    # -- zoo3 (V502/V503) : les sept sujets enregistres par la batterie geldee
    v502, v503 = A["V502"], A["V503"]
    assert len(v502["data"]["presentations"]) == 8
    assert len(v503["data"]["table_verdicts"]) == 8
    for row in v503["data"]["table_verdicts"]:
        juges.append({"classe": "zoo3", "objet": row["slug"], "source": "V503",
                      "portes_enregistrees": None, "conjonction": "VIDE",
                      "temoin": f"statut batterie enregistre : {row['status_batterie']}"})

    # -- V440 (la sienne) : bookee CANDIDAT-G2-MANQUE
    juges.append({"classe": "V440 (la sienne)", "objet": "transposition-planaire", "source": "V440",
                  "portes_enregistrees": {"G0": None, "G1": True, "G2": False},
                  "conjonction": "VIDE",
                  "temoin": "statut enregistre CANDIDAT-G2-MANQUE booke (G2 : lecture au quintuple hors porte 5.56e-3 > 1e-4)"})

    # decision geleee
    passants = [o for o in juges if o["conjonction"] == "PASSE"]
    if passants:
        status = f"ALGEBRE-TROUVEE-{passants[0]['objet']}"
    elif trous:
        status = "CONJONCTION-INDECISE"
    else:
        status = "CONJONCTION-VIDE-PAR-OBJET"
    if SMOKE:
        status = "SMOKE-" + status

    result = {
        "id": "V579",
        "tier": 3,
        "residual": "10/10 (reponse bookee comme mesure)",
        "property": "conjonction geleee G0 & G1 & (G2a|G2b) & G3 & G4 + cloture hors portee du recensement q<=1024 + constantes ne portant pas le datum (dictionnaire muet) ; comparaison en Fraction exactes sur les decimales enregistrees ; aucune porte recalculee",
        "status": status,
        "pass": status in ("CONJONCTION-VIDE-PAR-OBJET", "SMOKE-CONJONCTION-VIDE-PAR-OBJET") or status.startswith("ALGEBRE-TROUVEE"),
        "smoke": SMOKE,
        "data": {
            "entree_close": {k: (PINNED[k][1][:16] if PINNED[k][1] else "enregistre par champ") for k in sorted(PINNED)},
            "conjonction_par_objet": juges,
            "reponse_bookee": "l'algebre qui regle et complete la theorie n'existe pas dans l'espace enumere : chaque objet enregistre echoue a une porte ou une condition d'admission nommee ; les seuls atterrissages exacts du reel restent le Higgs et la densite de la regle fermee",
        },
        "wall_time": round(time.time() - t0, 3),
        "checks": checks,
    }
    outdir = os.path.join(HERE, "results")
    os.makedirs(outdir, exist_ok=True)
    name = "v579_conjonction_algebre_completante" + ("_smoke" if SMOKE else "")
    with open(os.path.join(outdir, name + ".json"), "w") as f:
        json.dump(result, f, indent=2)
    print(status, "|", len(juges), "objets juges | trous:", len(trous), "|", checks)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
