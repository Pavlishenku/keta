<p align="center"><img src="https://raw.githubusercontent.com/pavlishenku/keta/main/.github/banner.png" alt="keta, finite element analysis of bridges" width="100%"></p>

# keta

Noyau de calcul par éléments finis pour les structures à barres et les ouvrages d'art, écrit en
C++20 et piloté depuis Python.

*Finite-element kernel for bar structures and bridges, written in C++20 and driven from Python.*

## Installation

```sh
pip install keta
```

Roues pour Linux et Windows, Python 3.11 à 3.14. Depuis les sources (compilateur C++20 et
CMake 3.20 ou plus) : `pip install .`

## Exemple

```python
import keta

m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(10, 0, 0)
poutre = m.bars.add(a, b, section=m.sections.catalog("IPE400"), material=m.materials.steel())
m.supports.add(a, block="dx dy dz rx rz")
m.supports.add(b, block="dy dz rz")
q = m.cases.add("q", "variable")
q.udl(poutre, wz=-20e3)                          # 20 kN/m

s = m.analyze()[q]
print(s.forces(poutre).at(xi=0.5))               # mi-portée : My = qL²/8 = 250 kN·m
print(s.displacement(b))                         # ux uy uz rx ry rz
```

La version 2.0 change l'écriture des scripts de la 1.0, pas leurs résultats : l'annexe « Passer
de la 1.0 à la 2.0 » du manuel donne la correspondance.

## Interface graphique

Windows 10 et 11 (64 bits) : décompresser `dist/keta_graphique-0.9.0-windows-x64.zip` et lancer
`keta_graphique.bat`.

## Documentation

https://pavlishenku.github.io/keta

## Avertissement

keta est un outil d'aide au calcul, fourni « tel quel », sans garantie d'aucune sorte. Ses
résultats doivent être vérifiés par un ingénieur qualifié, par un calcul indépendant, avant toute
utilisation dans une étude, une justification ou une construction.

## Licence

MIT, voir [`LICENSE`](LICENSE).
