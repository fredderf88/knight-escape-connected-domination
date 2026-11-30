# Domination connexe asymptotique dans les graphes de cavaliers et empilements d'évasion

**Document de travail — Matthieu Paoli (novembre 2026)**

Ce dépôt rassemble le document de travail, les données exactes issues de solveurs et les témoins vérifiables indépendamment concernant les problèmes d'évasion de pièces sur échiquier $n \times n$ et la domination connexe dans les graphes de cavaliers.

## Résultats principaux

* **Cavaliers (`A337722`, `A375762`, `A382047`) :** démonstration de l'existence et de l'égalité de la densité asymptotique commune $c_N$ des trois suites, avec l'encadrement strict :
  $$\frac{5}{6} \le c_N \le \frac{1733}{2023} < \frac{6}{7}.$$
* **Fous (`A337746`) :** correction de $a(9) = 59$ (au lieu de $57$) avec grille témoin vérifiée sous `clingo 5.8.3`, et calcul exact des termes $a(12)$ à $a(16)$ (`104, 120, 140, 158, 180`).

## Contenu du dépôt

* `theoreme_cavaliers_paoli.pdf` — Document de travail complet (définitions, théorème, quatre lemmes détaillés et note de transparence).
* `REPORT_THEOREMS_DATA.md` — Synthèse technique des calculs exacts et des modèles utilisés.
* `verify_all_independent.py` — Script Python autonome vérifiant la validité de chaque témoin indépendamment des solveurs.
* `*.json` (ou dossier `witnesses/`) — Configurations témoins exactes issues des solveurs.

## Vérification rapide

```bash
python3 verify_all_independent.py
```

## Note méthodologique et transparence

Ce dépôt correspond à un **document de travail** produit selon un protocole hybride :
* **Calculs exacts :** OR-Tools CP-SAT, HiGHS (MILP) et PySAT, avec vérification indépendante des témoins par script Python (et contrôle sur `bishops-game.lp` via `clingo 5.8.3` pour `A337746`).
* **Rédaction et audit des preuves :** les démonstrations du PDF ont été rédigées avec l'assistance d'un modèle d'IA (Gemini), puis auditées de manière contradictoire par un second modèle (Claude) et par script pour l'analyse des sous-cas géométriques.
* **Statut :** la vérification humaine indépendante par un pair académique est en cours ; une recherche bibliographique préliminaire (OEIS, arXiv) n'a pas identifié de borne stricte équivalente $< 6/7$, sans garantie d'exhaustivité.

## Références OEIS

* [A337722](https://oeis.org/A337722) — Cavaliers avec chemin d'évasion hors échiquier
* [A375762](https://oeis.org/A375762) — Cavaliers avec chemin d'évasion vers le bord
* [A382047](https://oeis.org/A382047) — Nombre de domination connexe du graphe du cavalier
* [A337746](https://oeis.org/A337746) — Fous avec chemin d'évasion vers le bord
