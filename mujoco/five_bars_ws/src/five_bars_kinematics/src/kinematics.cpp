// Modèles géométriques du système 5 barres.
// Voir include/five_bars_kinematics/kinematics.hpp pour les conventions.

#include "five_bars_kinematics/kinematics.hpp"

#include <algorithm>
#include <cmath>

namespace five_bars_kinematics
{

std::optional<PenPosition> forwardKinematics(const JointAngles & q, const Geometry & geometry)
{
  const Geometry & g = geometry;

  // Position des coudes A2 et A4
  const double x2 = g.l1 * std::cos(q.q1);
  const double y2 = g.l1 * std::sin(q.q1);
  const double x4 = g.l0 + g.l4 * std::cos(q.q4);
  const double y4 = g.l4 * std::sin(q.q4);

  // Distance A2A4 et test de fermeture de la chaîne
  const double d = std::hypot(x4 - x2, y4 - y2);
  if (d == 0.0 || d > g.l2 + g.l3 || d < std::abs(g.l2 - g.l3)) {
    return std::nullopt;
  }

  // A3 = intersection des cercles (A2, l2) et (A4, l3), à gauche de A2->A4
  const double a = (g.l2 * g.l2 - g.l3 * g.l3 + d * d) / (2.0 * d);
  const double h = std::sqrt(std::max(g.l2 * g.l2 - a * a, 0.0));
  const double ux = (x4 - x2) / d;
  const double uy = (y4 - y2) / d;
  const double x3 = x2 + a * ux - h * uy;
  const double y3 = y2 + a * uy + h * ux;

  // Pointe du stylo : P = A3 + pen_dx * u2 + pen_dy * v2
  const double u2x = (x3 - x2) / g.l2;
  const double u2y = (y3 - y2) / g.l2;
  PenPosition p;
  p.x = x3 + g.pen_dx * u2x - g.pen_dy * u2y;
  p.y = y3 + g.pen_dx * u2y + g.pen_dy * u2x;
  return p;
}

std::optional<JointAngles> inverseKinematics(const PenPosition & p, const Geometry & geometry)
{
  const Geometry & g = geometry;

  // Le stylo est fixe sur link2 : |A2P| = r et angle beta entre A2A3 et A2P
  const double r = std::hypot(g.l2 + g.pen_dx, g.pen_dy);
  const double beta = std::atan2(g.pen_dy, g.l2 + g.pen_dx);

  // A2 = intersection des cercles (A1, l1) et (P, r), à gauche de A1->P
  double d = std::hypot(p.x, p.y);
  if (d == 0.0 || d > g.l1 + r || d < std::abs(g.l1 - r)) {
    return std::nullopt;
  }
  double a = (g.l1 * g.l1 - r * r + d * d) / (2.0 * d);
  double h = std::sqrt(std::max(g.l1 * g.l1 - a * a, 0.0));
  double ux = p.x / d;
  double uy = p.y / d;
  const double x2 = a * ux - h * uy;
  const double y2 = a * uy + h * ux;

  // A3 : direction A2->P tournée de -beta, à distance l2 de A2
  const double phi = std::atan2(p.y - y2, p.x - x2) - beta;
  const double x3 = x2 + g.l2 * std::cos(phi);
  const double y3 = y2 + g.l2 * std::sin(phi);

  // A4 = intersection des cercles (A5, l4) et (A3, l3), à droite de A5->A3
  d = std::hypot(x3 - g.l0, y3);
  if (d == 0.0 || d > g.l4 + g.l3 || d < std::abs(g.l4 - g.l3)) {
    return std::nullopt;
  }
  a = (g.l4 * g.l4 - g.l3 * g.l3 + d * d) / (2.0 * d);
  h = std::sqrt(std::max(g.l4 * g.l4 - a * a, 0.0));
  ux = (x3 - g.l0) / d;
  uy = y3 / d;
  const double x4 = g.l0 + a * ux + h * uy;
  const double y4 = a * uy - h * ux;

  JointAngles q;
  q.q1 = std::atan2(y2, x2);
  q.q4 = std::atan2(y4, x4 - g.l0);
  return q;
}

}  // namespace five_bars_kinematics