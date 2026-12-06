#include "aletas/exportar.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

#include "aletas/simulador.hpp"

namespace aletas {

json Validacao::para_json() const {
  return {{"apogeu_m", a.apogeu},
          {"erro_m", a.f},
          {"sm_trilho_cal", a.sm_trilho},
          {"sm_min_cal", a.sm_min},
          {"sm_max_cal", a.sm_max},
          {"sf_flutter_min", a.sf_flutter},
          {"rolamento_max_hz", a.p_hz},
          {"v_max_m_s", a.v_max},
          {"massa_aletas_kg", a.massa_aletas},
          {"area_uma_aleta_m2", a.area},
          {"viavel", a.viavel()},
          {"violacao", a.violacao},
          {"g", a.g},
          {"criterios",
           {{"sm_trilho_maior_igual_1_5", sm_trilho_ok},
            {"sm_no_voo_propulsado_na_faixa", sm_voo_ok},
            {"flutter_margem_50pct", flutter_ok},
            {"rolamento", rolamento_ok},
            {"erro_apogeu_menor_igual_1pct", erro_1pct_ok}}},
          {"flutter_rocketpy_sf_min", resposta.value("rocketpy_flutter_sf_min", NAN)}};
}

Validacao validar(const Problema& pr, Simulador& sim, const Vetor& x) {
  Validacao v;
  json ped = pr.pedido(x, true);
  if (ped.is_null()) {
    v.a = pr.avaliar_geometria_invalida(x);
    return v;
  }
  ped["flutter"] = {{"espessura", pr.espessura(x)}, {"G", pr.instancia().G}};
  v.resposta = sim.simular(ped);
  v.a = pr.avaliar_resposta(x, v.resposta);
  const Config& c = pr.config();
  v.sm_trilho_ok = v.a.sm_trilho >= c.sm_min;
  v.sm_voo_ok = v.a.sm_min >= c.sm_min && v.a.sm_max <= c.sm_max;
  v.flutter_ok = v.a.sf_flutter >= 1.0 + c.margem_flutter;
  v.rolamento_ok = v.a.p_hz <= c.p_max_hz;
  v.erro_1pct_ok = v.a.f <= 0.01 * pr.alvo();
  return v;
}

std::string csv_vertices(const Poligono& p) {
  std::ostringstream s;
  s << std::setprecision(10) << "x_m,y_m\n";
  for (const auto& v : p) s << v.x << "," << v.y << "\n";
  return s.str();
}

std::string svg_aleta(const Poligono& p, const std::string& titulo) {
  // Escala real: 1 unidade do viewBox = 1 mm; margem de 10 mm; y para cima.
  double xmin = 0, xmax = 0, ymax = 0;
  for (const auto& v : p) { xmin = std::min(xmin, v.x); xmax = std::max(xmax, v.x); ymax = std::max(ymax, v.y); }
  const double m = 10, w = (xmax - xmin) * 1000 + 2 * m, h = ymax * 1000 + 2 * m + 12;
  std::ostringstream s;
  s << std::fixed << std::setprecision(3);
  s << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
    << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << w << "mm\" height=\"" << h
    << "mm\" viewBox=\"0 0 " << w << " " << h << "\">\n"
    << "  <title>" << titulo << "</title>\n"
    << "  <polygon fill=\"#dfe7f2\" stroke=\"#1e2027\" stroke-width=\"0.4\" points=\"";
  for (const auto& v : p) s << (v.x - xmin) * 1000 + m << "," << h - 12 - m - v.y * 1000 << " ";
  s << "\"/>\n  <line x1=\"" << m - 5 << "\" y1=\"" << h - 12 - m << "\" x2=\"" << w - m + 5
    << "\" y2=\"" << h - 12 - m << "\" stroke=\"#e5322d\" stroke-width=\"0.6\"/>\n"
    << "  <text x=\"" << m << "\" y=\"" << h - 4 << "\" font-family=\"sans-serif\" font-size=\"4\">"
    << titulo << " (escala 1:1, mm; linha vermelha = raiz)</text>\n</svg>\n";
  return s.str();
}

std::string dxf_aleta(const Poligono& p) {
  // DXF mínimo (AutoCAD 2000) com uma LWPOLYLINE fechada em milímetros.
  std::ostringstream s;
  s << std::setprecision(10);
  s << "0\nSECTION\n2\nHEADER\n9\n$ACADVER\n1\nAC1015\n9\n$INSUNITS\n70\n4\n0\nENDSEC\n"
    << "0\nSECTION\n2\nENTITIES\n0\nLWPOLYLINE\n8\nALETA\n90\n" << p.size() << "\n70\n1\n";
  for (const auto& v : p) s << "10\n" << v.x * 1000 << "\n20\n" << v.y * 1000 << "\n";
  s << "0\nENDSEC\n0\nEOF\n";
  return s.str();
}

json json_aleta(const Problema& pr, const Vetor& x, const Validacao& v) {
  const Poligono p = pr.vertices(x);
  json pts = json::array();
  for (const auto& q : p) pts.push_back({q.x, q.y});
  json var = json::object();
  const auto nomes = pr.nomes_variaveis();
  for (size_t i = 0; i < x.size(); ++i) var[nomes[i]] = x[i];
  return {{"instancia", pr.instancia().nome},
          {"representacao", nome(pr.representacao())},
          {"alvo_m", pr.alvo()},
          {"n_aletas", pr.instancia().n_aletas},
          {"variaveis", var},
          {"vertices_m", pts},
          {"espessura_m", pr.espessura(x)},
          {"posicao_bordo_ataque_raiz_m", pr.posicao(x)},
          {"material", pr.instancia().meta.at("material")},
          {"validacao_passo_fino", v.para_json()}};
}

void exportar_aleta(const Problema& pr, const Vetor& x, const Validacao& v, const std::string& dir) {
  std::filesystem::create_directories(dir);
  const Poligono p = pr.vertices(x);
  const std::string titulo = pr.instancia().nome + " - " + nome(pr.representacao());
  std::ofstream(dir + "/aleta.csv") << csv_vertices(p);
  std::ofstream(dir + "/aleta.svg") << svg_aleta(p, titulo);
  std::ofstream(dir + "/aleta.dxf") << dxf_aleta(p);
  std::ofstream(dir + "/aleta.json") << json_aleta(pr, x, v).dump(2) << "\n";
}

}  // namespace aletas
