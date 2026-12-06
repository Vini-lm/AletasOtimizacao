// Geometria plana da aleta: polígono no sistema local da aleta.
// x: axial, para trás, a partir do bordo de ataque da raiz; y: envergadura (radial).
// O polígono vai de P0 = (0,0) pelos vértices externos até (C_r, 0) e fecha pela raiz.
#pragma once
#include <vector>

namespace aletas {

struct Ponto {
  double x = 0, y = 0;
};
using Poligono = std::vector<Ponto>;

// Integrais de área do polígono (fórmulas de Green), com sinal da orientação.
struct Momentos {
  double area = 0;  // |A|
  double cx = 0, cy = 0;  // centroide
  double ixx = 0;  // ∫∫ (x - cx)^2 dA  (em torno do centroide)
  double iy2 = 0;  // ∫∫ y^2 dA         (em torno da raiz, y = 0)
  double area_assinada = 0;
};
Momentos momentos(const Poligono& p);

// Número de pares de arestas não adjacentes que se cruzam (0 = polígono simples).
int n_autointersecoes(const Poligono& p);

double envergadura(const Poligono& p);  // max y
// Corda total na altura y (soma dos trechos do polígono cortados pela horizontal).
double corda_em(const Poligono& p, double y);
// Corda média aerodinâmica: (1/A) ∫ c(y)^2 dy (integração numérica por faixas).
double corda_media_aerodinamica(const Poligono& p, int faixas = 400);
// Enflechamento efetivo do bordo de ataque: ângulo da reta de P0 ao primeiro vértice
// de envergadura máxima (exato para a trapezoidal).
double enflechamento_bordo_ataque(const Poligono& p);

}  // namespace aletas
