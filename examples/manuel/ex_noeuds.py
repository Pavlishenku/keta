# Génération des noeuds et des barres par des boucles Python.
import math
import keta

m = keta.Model()
# 1) Une file de 11 noeuds tous les 2 m le long de X (numéros 1 à 11)
file_x = [m.nodes.add(2.0 * i, 0.0, 0.0) for i in range(11)]
# 2) Un arc de cercle de rayon 15 m, 9 noeuds, dans le plan XZ
R, ouverture = 15.0, math.radians(80)
arc = []
for i in range(9):
    t = -ouverture / 2 + ouverture * i / 8
    arc.append(m.nodes.add(10.0 + R * math.sin(t), 8.0, R * math.cos(t) - R * math.cos(ouverture / 2)))
# 3) Une grille de 4 x 3 noeuds (numérotation par lignes : x varie le plus vite)
grille = m.nodes.grid([0.0, 3.0, 6.0, 9.0], [20.0, 22.5, 25.0])
lignes = [grille[4 * j:4 * j + 4] for j in range(3)]

acier, sec = m.materials.steel(), m.sections.catalog("HEA200")
barres_x = [m.bars.add(file_x[i], file_x[i + 1], section=sec, material=acier) for i in range(10)]
barres_arc = m.bars.chain(arc, section=sec, material=acier).bars    # une barre par paire de noeuds voisins
print("premier et dernier noeud de la file :", file_x[0], file_x[-1])
print("noeuds de l'arc :", [n.id for n in arc])
print("ligne 2 de la grille :", [n.id for n in lignes[1]])
print("barres de l'arc :", [b.id for b in barres_arc])
print(m)
