// Testes puros da modelagem (sem RocketPy). Verificações independentes: integração por
// grade com teste ponto-no-polígono, fórmulas analíticas do trapézio e casos-limite.
#include <cmath>

#include "aletas/modelo.hpp"
#include "teste.hpp"

using namespace aletas;

static Instancia inst_genesis() {
  Instancia in;
  in.nome = "genesis";
  in.n_aletas = 4;
  in.raio = 0.047;
  in.massa = 9.214;
  in.cg = 0.895;
  in.i11 = 7.5046;
  in.i33 = 0.042241;
  in.sinal = 1;
  in.posicao0 = 0.25;
  in.cr0 = 0.2;
  in.ct0 = 0.11;
  in.s0 = 0.105;
  in.xr0 = 0.09;
  in.t0 = 0.003;
  in.z_cauda = 0;
  in.z_coifa_base = 2.102;
  in.G = 4.1e9;
  in.rho = 1850;
  for (int i = 0; i <= 150; ++i) in.grade_mach.push_back(i * 0.02);
  return in;
}

static bool dentro(const Poligono& p, double x, double y) {  // ray casting
  bool d = false;
  for (size_t i = 0, j = p.size() - 1; i < p.size(); j = i++)
    if (((p[i].y > y) != (p[j].y > y)) &&
        (x < (p[j].x - p[i].x) * (y - p[i].y) / (p[j].y - p[i].y) + p[i].x))
      d = !d;
  return d;
}

struct Grade { double a = 0, cx = 0, cy = 0, ixx = 0, iy2 = 0; };
static Grade integrar_grade(const Poligono& p, int n = 1500) {
  double xmin = 1e9, xmax = -1e9, ymin = 1e9, ymax = -1e9;
  for (auto& v : p) { xmin = std::min(xmin, v.x); xmax = std::max(xmax, v.x); ymin = std::min(ymin, v.y); ymax = std::max(ymax, v.y); }
  const double hx = (xmax - xmin) / n, hy = (ymax - ymin) / n;
  Grade g; double sx = 0, sy = 0, sxx = 0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      const double x = xmin + (i + 0.5) * hx, y = ymin + (j + 0.5) * hy;
      if (!dentro(p, x, y)) continue;
      const double da = hx * hy;
      g.a += da; sx += x * da; sy += y * da; sxx += x * x * da; g.iy2 += y * y * da;
    }
  g.cx = sx / g.a; g.cy = sy / g.a; g.ixx = sxx - g.a * g.cx * g.cx;
  return g;
}

TESTE(trapezoidal_para_vertices) {
  Problema pr(inst_genesis(), Representacao::Trapezoidal, 3000);
  const Vetor x = pr.x_original();
  CHECA(x.size() == 6u);
  const Poligono p = pr.vertices(x);
  CHECA(p.size() == 4u);
  CHECA_PERTO(p[1].x, 0.09, 1e-12); CHECA_PERTO(p[1].y, 0.105, 1e-12);
  CHECA_PERTO(p[2].x, 0.20, 1e-12); CHECA_PERTO(p[2].y, 0.105, 1e-12);
  CHECA_PERTO(p[3].x, 0.20, 1e-12); CHECA_PERTO(p[3].y, 0.0, 1e-12);
  // x_T = [C_r, λ, S, β, X_B, τ] arbitrário: C_t = λ C_r, X_R = β (C_r - C_t).
  const Poligono q = pr.vertices({0.3, 0.5, 0.1, 0.4, 0.0, 0.01});
  CHECA_PERTO(q[1].x, 0.4 * (0.3 - 0.15), 1e-12);
  CHECA_PERTO(q[2].x, 0.4 * 0.15 + 0.15, 1e-12);
  CHECA_PERTO(pr.espessura({0.3, 0.5, 0.1, 0.4, 0.0, 0.01}), 0.003, 1e-15);
}

TESTE(fora_dos_limites) {  // X_B = -0,2 m está fora de ±0,5 C_r0 = ±0,1 m
  Problema pr(inst_genesis(), Representacao::Trapezoidal, 3000);
  Vetor x = pr.x_original();
  CHECA(pr.fora_dos_limites(x) == -1);
  x[4] = -0.2;
  CHECA(pr.fora_dos_limites(x) == 4);
  CHECA(pr.fora_dos_limites(pr.limitar(x)) == -1);
  x[4] = pr.superior()[4] * (1 + 1e-12);  // erro de arredondamento é tolerado
  CHECA(pr.fora_dos_limites(x) == -1);
}

TESTE(livre_original_mesma_forma) {
  Problema tr(inst_genesis(), Representacao::Trapezoidal, 3000);
  Problema lv(inst_genesis(), Representacao::Livre, 3000);
  CHECA(lv.dimensao() == 11);
  const Momentos a = momentos(tr.vertices(tr.x_original()));
  const Momentos b = momentos(lv.vertices(lv.x_original()));
  CHECA_PERTO(a.area, b.area, 1e-15);
  CHECA_PERTO(a.cx, b.cx, 1e-12);
  CHECA_PERTO(a.cy, b.cy, 1e-12);
  CHECA(n_autointersecoes(lv.vertices(lv.x_original())) == 0);
  for (double g : lv.g_geo(lv.x_original())) CHECA(g <= 1e-12);
  for (double g : tr.g_geo(tr.x_original())) CHECA(g <= 1e-12);
}

TESTE(autointersecao) {
  const Poligono simples = {{0, 0}, {0.1, 0.1}, {0.2, 0.1}, {0.25, 0}};
  const Poligono gravata = {{0, 0}, {0.2, 0.1}, {0.0, 0.1}, {0.2, 0}};  // cruza
  const Poligono concava = {{0, 0}, {0.05, 0.1}, {0.1, 0.03}, {0.15, 0.1}, {0.2, 0}};
  const Poligono laco = {{0, 0}, {0.3, 0.1}, {0.25, 0.15}, {0.1, 0.05}, {0.05, 0.12}, {0.2, 0}};
  CHECA(n_autointersecoes(simples) == 0);
  CHECA(n_autointersecoes(gravata) > 0);
  CHECA(n_autointersecoes(concava) == 0);
  CHECA(n_autointersecoes(laco) > 0);
  Problema lv(inst_genesis(), Representacao::Livre, 3000);
  Vetor x = lv.x_original();
  x[3] = 1.2; x[4] = 0.4;  // P1 depois de P2: arestas se cruzam
  CHECA(lv.g_geo(x)[0] > 0);
  CHECA(lv.pedido(x).is_null());  // geometria inválida não é simulada
}

TESTE(area_centroide_e_momentos_vs_grade) {
  const std::vector<Poligono> casos = {
      {{0, 0}, {0.09, 0.105}, {0.2, 0.105}, {0.2, 0}},
      {{0, 0}, {0.05, 0.1}, {0.1, 0.03}, {0.15, 0.1}, {0.2, 0}},
      {{0, 0}, {0.02, 0.08}, {0.12, 0.13}, {0.28, 0.09}, {0.25, 0.02}, {0.18, 0}}};
  for (const auto& p : casos) {
    const Momentos m = momentos(p);
    const Grade g = integrar_grade(p);
    CHECA_PERTO(m.area / g.a, 1.0, 2e-3);
    CHECA_PERTO(m.cx, g.cx, 2e-4);
    CHECA_PERTO(m.cy, g.cy, 2e-4);
    CHECA_PERTO(m.ixx / g.ixx, 1.0, 5e-3);
    CHECA_PERTO(m.iy2 / g.iy2, 1.0, 5e-3);
  }
  // Trapézio: fórmulas fechadas.
  const double cr = 0.2, ct = 0.11, s = 0.105, xr = 0.09;
  const Momentos m = momentos({{0, 0}, {xr, s}, {xr + ct, s}, {cr, 0}});
  CHECA_PERTO(m.area, (cr + ct) * s / 2, 1e-15);
  CHECA_PERTO(m.cy, s * (cr + 2 * ct) / (3 * (cr + ct)), 1e-12);
  const double lam = ct / cr;
  const double mac = corda_media_aerodinamica({{0, 0}, {xr, s}, {xr + ct, s}, {cr, 0}});
  CHECA_PERTO(mac, 2.0 / 3.0 * cr * (1 + lam + lam * lam) / (1 + lam), 1e-6);
}

TESTE(original_tem_delta_nulo) {
  const Instancia in = inst_genesis();
  for (auto rep : {Representacao::Trapezoidal, Representacao::Livre}) {
    Problema pr(in, rep, 3000);
    const Vetor x = pr.x_original();
    const Poligono p = pr.vertices(x);
    const AjusteMassa am = ajustar_massa(p, pr.espessura(x), pr.posicao(x), in);
    CHECA_PERTO(am.massa, in.massa, 1e-12);
    CHECA_PERTO(am.cg, in.cg, 1e-12);
    CHECA_PERTO(am.i11, in.i11, 1e-10);
    CHECA_PERTO(am.i33, in.i33, 1e-12);
    for (double d : delta_cd(p, pr.espessura(x), in)) CHECA_PERTO(d, 0.0, 1e-12);
  }
}

TESTE(massa_e_arrasto_coerentes) {
  const Instancia in = inst_genesis();
  const Poligono p = in.poligono_original();
  // Massa de 4 aletas G10 de 3 mm: n ρ t A.
  const double a = (0.2 + 0.11) * 0.105 / 2;
  CHECA_PERTO(massa_aletas(p, 0.003, 0.25, in).m, 4 * 1850 * 0.003 * a, 1e-12);
  // Dobrar a espessura acrescenta exatamente a massa das aletas originais.
  const AjusteMassa am = ajustar_massa(p, 0.006, 0.25, in);
  CHECA_PERTO(am.massa - in.massa, 4 * 1850 * 0.003 * a, 1e-12);
  // CG das aletas está atrás do CG do foguete (z menor): o CG novo vai para a cauda.
  CHECA(am.cg < in.cg);
  // Aleta maior => mais arrasto em todo Mach; mais grossa => mais arrasto de pressão.
  const Poligono g = {{0, 0}, {0.135, 0.1575}, {0.3, 0.1575}, {0.3, 0}};
  for (double m : {0.0, 0.3, 0.8, 0.95, 1.2, 2.0}) {
    CHECA(cd_aletas(g, 0.003, m, in) > cd_aletas(p, 0.003, m, in));
    CHECA(cd_aletas(p, 0.004, m, in) > cd_aletas(p, 0.003, m, in));
  }
  // Continuidade na transição: K_LE(0,9) ≈ 1, K_LE(1) = 0,8215.
  CHECA_PERTO(cd_bordo_ataque(0.9 - 1e-9), 0.998756, 1e-5);
  CHECA_PERTO(cd_bordo_ataque(1.0), 0.8215, 1e-12);
  CHECA_PERTO(cd_base(1.0 - 1e-12), 0.25, 1e-9);
  CHECA_PERTO(cd_base(1.0), 0.25, 1e-12);
  // Ordem de grandeza: arrasto das aletas originais em M = 0,3 entre 0,02 e 0,3.
  const double c = cd_aletas(p, 0.003, 0.3, in);
  CHECA(c > 0.02 && c < 0.3);
}

TESTE(flutter_igual_formula_rocketpy) {
  const double cr = 0.2, ct = 0.11, s = 0.105, t = 0.003, G = 4.1e9, P = 101325;
  const double area = (cr + ct) * s / 2, ar = s * s / area, lam = ct / cr;
  const double ref = std::sqrt(G * 2 * (ar + 2) * std::pow(t / cr, 3) /
                               (1.337 * std::pow(ar, 3) * (lam + 1) * P));
  CHECA_PERTO(mach_flutter({{0, 0}, {0.09, s}, {0.2, s}, {cr, 0}}, t, G, P), ref, 1e-12);
  // Mais espessura => flutter mais alto.
  CHECA(mach_flutter({{0, 0}, {0.09, s}, {0.2, s}, {cr, 0}}, 2 * t, G, P) > ref);
}

TESTE(regras_de_deb) {
  Avaliacao v1, v2, i1, i2;
  v1.f = 10; v1.violacao = 0;
  v2.f = 20; v2.violacao = 0;
  i1.f = 1; i1.violacao = 0.5;
  i2.f = 0; i2.violacao = 2.0;
  CHECA(deb_melhor(v2, i1));   // 1) viável vence inviável (mesmo com f pior)
  CHECA(!deb_melhor(i1, v2));
  CHECA(deb_melhor(v1, v2));   // 2) entre viáveis, menor erro
  CHECA(!deb_melhor(v2, v1));
  CHECA(deb_melhor(i1, i2));   // 3) entre inviáveis, menor violação (f é ignorado)
  CHECA(!deb_melhor(i2, i1));
}

int main() { return roda_testes(); }
