#include "aletas/geometria.hpp"

#include <algorithm>
#include <cmath>

namespace aletas {

Momentos momentos(const Poligono& p) {
  // Fórmulas de Green para polígonos: A, ∫x, ∫y, ∫x², ∫y².
  double a2 = 0, sx = 0, sy = 0, sxx = 0, syy = 0;
  const size_t n = p.size();
  for (size_t i = 0; i < n; ++i) {
    const Ponto& u = p[i];
    const Ponto& v = p[(i + 1) % n];
    const double c = u.x * v.y - v.x * u.y;
    a2 += c;
    sx += (u.x + v.x) * c;
    sy += (u.y + v.y) * c;
    sxx += (u.x * u.x + u.x * v.x + v.x * v.x) * c;
    syy += (u.y * u.y + u.y * v.y + v.y * v.y) * c;
  }
  Momentos m;
  m.area_assinada = a2 / 2.0;
  if (std::fabs(a2) < 1e-300) return m;
  const double A = a2 / 2.0;
  m.area = std::fabs(A);
  m.cx = sx / (6.0 * A);
  m.cy = sy / (6.0 * A);
  // ∫x² dA = sxx/12 (com o sinal da orientação); passa para o centroide.
  const double ix2 = sxx / 12.0 * (A > 0 ? 1 : -1);
  m.iy2 = syy / 12.0 * (A > 0 ? 1 : -1);
  m.ixx = ix2 - m.area * m.cx * m.cx;
  return m;
}

static double cruz(const Ponto& o, const Ponto& a, const Ponto& b) {
  return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

static bool segmentos_cruzam(const Ponto& a, const Ponto& b, const Ponto& c, const Ponto& d) {
  const double d1 = cruz(c, d, a), d2 = cruz(c, d, b), d3 = cruz(a, b, c), d4 = cruz(a, b, d);
  const double eps = 1e-14;
  if (((d1 > eps && d2 < -eps) || (d1 < -eps && d2 > eps)) &&
      ((d3 > eps && d4 < -eps) || (d3 < -eps && d4 > eps)))
    return true;
  // Casos colineares/encostados: verifica sobreposição dentro da caixa.
  auto na_caixa = [](const Ponto& p, const Ponto& q, const Ponto& r) {
    return std::min(p.x, q.x) - 1e-12 <= r.x && r.x <= std::max(p.x, q.x) + 1e-12 &&
           std::min(p.y, q.y) - 1e-12 <= r.y && r.y <= std::max(p.y, q.y) + 1e-12;
  };
  if (std::fabs(d1) <= eps && na_caixa(c, d, a)) return true;
  if (std::fabs(d2) <= eps && na_caixa(c, d, b)) return true;
  if (std::fabs(d3) <= eps && na_caixa(a, b, c)) return true;
  if (std::fabs(d4) <= eps && na_caixa(a, b, d)) return true;
  return false;
}

int n_autointersecoes(const Poligono& p) {
  const size_t n = p.size();
  int k = 0;
  for (size_t i = 0; i < n; ++i)
    for (size_t j = i + 1; j < n; ++j) {
      const bool adjacentes = (j == i + 1) || (i == 0 && j == n - 1);
      if (adjacentes) continue;
      if (segmentos_cruzam(p[i], p[(i + 1) % n], p[j], p[(j + 1) % n])) ++k;
    }
  return k;
}

double envergadura(const Poligono& p) {
  double s = 0;
  for (const auto& q : p) s = std::max(s, q.y);
  return s;
}

double corda_em(const Poligono& p, double y) {
  std::vector<double> xs;
  const size_t n = p.size();
  for (size_t i = 0; i < n; ++i) {
    const Ponto& a = p[i];
    const Ponto& b = p[(i + 1) % n];
    if ((a.y <= y && b.y > y) || (b.y <= y && a.y > y))
      xs.push_back(a.x + (y - a.y) * (b.x - a.x) / (b.y - a.y));
  }
  std::sort(xs.begin(), xs.end());
  double c = 0;
  for (size_t i = 0; i + 1 < xs.size(); i += 2) c += xs[i + 1] - xs[i];
  return c;
}

double corda_media_aerodinamica(const Poligono& p, int faixas) {
  const double s = envergadura(p);
  const double area = momentos(p).area;
  if (s <= 0 || area <= 0) return 0;
  const double h = s / faixas;
  double soma = 0;
  for (int i = 0; i < faixas; ++i) {
    const double c = corda_em(p, (i + 0.5) * h);  // regra do ponto médio
    soma += c * c * h;
  }
  return soma / area;
}

double enflechamento_bordo_ataque(const Poligono& p) {
  const double s = envergadura(p);
  for (const auto& q : p)
    if (q.y >= s - 1e-12) return std::atan2(q.x, s);
  return 0;
}

}  // namespace aletas
