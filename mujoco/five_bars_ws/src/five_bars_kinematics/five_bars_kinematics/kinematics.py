"""Modèles géométriques DIRECT et INVERSE du système 5 barres — À IMPLÉMENTER.

Les tests test/test_kinematics.py comparent ces fonctions à la simulation MuJoCo
(headless). Ils ÉCHOUENT tant que les fonctions ne sont pas implémentées.

Conventions (schéma cinématique du cours, repère R0) :
  * A1 = (0, 0) : axe du moteur gauche ; A5 = (l0, 0) : axe du moteur droit ;
  * q1 : angle ABSOLU (par rapport à x0) du bras gauche A1A2  (|A1A2| = l1) ;
  * q4 : angle ABSOLU (par rapport à x0) du bras droit  A5A4  (|A5A4| = l4) ;
  * avant-bras gauche A2A3 (l2), avant-bras droit A4A3 (l3), fermés en A3 ;
  * le stylo est fixé sur l'avant-bras gauche (link2), DÉCALÉ par rapport à A3 :
        P = A3 + pen_dx * u2 + pen_dy * v2
    avec u2 = (A3 - A2) / l2 et v2 = u2 tourné de +90° (vers la gauche de A2->A3).
  * toutes les longueurs en mètres, les angles en radians.

Mode d'assemblage attendu (celui du robot, du schéma et de la simulation) :
  * modèle direct : A3 est à GAUCHE du vecteur A2->A4 (le coude A3 "vers le haut",
    loin du bâti) ;
  * modèle inverse : A2 est à GAUCHE du vecteur A1->P (bras gauche "coude à gauche")
    et A4 est à DROITE du vecteur A5->A3 (bras droit "coude à droite").
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Optional, Tuple


@dataclass(frozen=True)
class Geometry:
    """Paramètres géométriques (m). Voir five_bars_description/config/geometry.yaml."""

    l0: float
    l1: float
    l2: float
    l3: float
    l4: float
    pen_dx: float
    pen_dy: float


def forward_kinematics(q1: float, q4: float, geometry: Geometry) -> Optional[Tuple[float, float]]:
    """Modèle géométrique direct.

    :param q1: angle absolu du bras gauche (rad)
    :param q4: angle absolu du bras droit (rad)
    :param geometry: paramètres géométriques
    :return: (x, y) de la pointe du stylo dans R0 (m), ou None si la chaîne ne
             peut pas se fermer pour ces angles (|A2A4| > l2 + l3 ou < |l2 - l3|).
    """
    g = geometry

    # Position des coudes A2 et A4
    x2 = g.l1 * math.cos(q1)
    y2 = g.l1 * math.sin(q1)
    x4 = g.l0 + g.l4 * math.cos(q4)
    y4 = g.l4 * math.sin(q4)

    # Distance A2A4 et test de fermeture de la chaîne
    d = math.hypot(x4 - x2, y4 - y2)
    if d == 0 or d > g.l2 + g.l3 or d < abs(g.l2 - g.l3):
        return None

    # A3 = intersection des cercles (A2, l2) et (A4, l3), à gauche de A2->A4
    a = (g.l2**2 - g.l3**2 + d**2) / (2 * d)
    h = math.sqrt(max(g.l2**2 - a**2, 0.0))
    ux = (x4 - x2) / d
    uy = (y4 - y2) / d
    x3 = x2 + a * ux - h * uy
    y3 = y2 + a * uy + h * ux

    # Pointe du stylo : P = A3 + pen_dx * u2 + pen_dy * v2
    u2x = (x3 - x2) / g.l2
    u2y = (y3 - y2) / g.l2
    x = x3 + g.pen_dx * u2x - g.pen_dy * u2y
    y = y3 + g.pen_dx * u2y + g.pen_dy * u2x
    return (x, y)


def inverse_kinematics(x: float, y: float, geometry: Geometry) -> Optional[Tuple[float, float]]:
    """Modèle géométrique inverse.

    :param x: abscisse de la pointe du stylo dans R0 (m)
    :param y: ordonnée de la pointe du stylo dans R0 (m)
    :param geometry: paramètres géométriques
    :return: (q1, q4) en rad, dans ]-pi, pi], ou None si le point n'est pas atteignable.

    Indice : le stylo étant rigidement lié à link2, la chaîne A1 -> A2 -> P est un
    bras plan à 2 segments de longueurs l1 et |A2P|. Une fois A2 trouvé, on en déduit
    A3, puis A4 (et q4) par la chaîne droite A5 -> A4 -> A3.
    """
    g = geometry

    # Le stylo est fixe sur link2 : |A2P| = r et angle beta entre A2A3 et A2P
    r = math.hypot(g.l2 + g.pen_dx, g.pen_dy)
    beta = math.atan2(g.pen_dy, g.l2 + g.pen_dx)

    # A2 = intersection des cercles (A1, l1) et (P, r), à gauche de A1->P
    d = math.hypot(x, y)
    if d == 0 or d > g.l1 + r or d < abs(g.l1 - r):
        return None
    a = (g.l1**2 - r**2 + d**2) / (2 * d)
    h = math.sqrt(max(g.l1**2 - a**2, 0.0))
    ux = x / d
    uy = y / d
    x2 = a * ux - h * uy
    y2 = a * uy + h * ux
    q1 = math.atan2(y2, x2)

    # A3 : direction A2->P tournée de -beta, à distance l2 de A2
    phi = math.atan2(y - y2, x - x2) - beta
    x3 = x2 + g.l2 * math.cos(phi)
    y3 = y2 + g.l2 * math.sin(phi)

    # A4 = intersection des cercles (A5, l4) et (A3, l3), à droite de A5->A3
    d = math.hypot(x3 - g.l0, y3)
    if d == 0 or d > g.l4 + g.l3 or d < abs(g.l4 - g.l3):
        return None
    a = (g.l4**2 - g.l3**2 + d**2) / (2 * d)
    h = math.sqrt(max(g.l4**2 - a**2, 0.0))
    ux = (x3 - g.l0) / d
    uy = y3 / d
    x4 = g.l0 + a * ux + h * uy
    y4 = a * uy - h * ux
    q4 = math.atan2(y4, x4 - g.l0)

    return (q1, q4)