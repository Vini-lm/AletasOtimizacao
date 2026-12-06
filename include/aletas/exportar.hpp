// Validação final (passo fino) e exportação da aleta: CSV, SVG, DXF e JSON.
#pragma once
#include <string>

#include "aletas/modelo.hpp"

namespace aletas {

class Simulador;

struct Validacao {
  Avaliacao a;
  json resposta;                 // resposta bruta do RocketPy
  bool sm_trilho_ok = false;     // SM >= 1,5 cal na saída do trilho
  bool sm_voo_ok = false;        // SM dentro de [SM_min, SM_max] no voo propulsado
  bool flutter_ok = false;       // v_f >= 1,5 v
  bool rolamento_ok = false;     // |p| <= p_max
  bool erro_1pct_ok = false;     // |h - h*| <= 1% de h*
  json para_json() const;
};

// Simula x com passo máximo de 0,01 s e confere os critérios do slide 28.
Validacao validar(const Problema& pr, Simulador& sim, const Vetor& x);

std::string csv_vertices(const Poligono& p);
std::string svg_aleta(const Poligono& p, const std::string& titulo);
std::string dxf_aleta(const Poligono& p);
json json_aleta(const Problema& pr, const Vetor& x, const Validacao& v);

// Grava <dir>/aleta.csv, aleta.svg, aleta.dxf e aleta.json.
void exportar_aleta(const Problema& pr, const Vetor& x, const Validacao& v, const std::string& dir);

}  // namespace aletas
