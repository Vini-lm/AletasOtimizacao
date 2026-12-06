// Testes dos algoritmos em funções com ótimo conhecido e do reparo de geometrias.
#include <algorithm>
#include <cmath>
#include <set>

#include "aletas/algoritmos.hpp"
#include "teste.hpp"

using namespace aletas;

static Instancia inst(double sinal) {
  Instancia in;
  in.nome = "teste";
  in.n_aletas = 4; in.raio = 0.047; in.massa = 9.214; in.cg = 0.895;
  in.i11 = 7.5046; in.i33 = 0.042241; in.sinal = sinal;
  in.posicao0 = sinal > 0 ? 0.25 : 2.2; in.cr0 = 0.2; in.ct0 = 0.11; in.s0 = 0.105;
  in.xr0 = 0.09; in.t0 = 0.003;
  in.z_cauda = sinal > 0 ? 0.0 : 2.45; in.z_coifa_base = sinal > 0 ? 2.102 : 0.27;
  in.G = 4.1e9; in.rho = 1850;
  for (int i = 0; i <= 150; ++i) in.grade_mach.push_back(i * 0.02);
  return in;
}

TESTE(hipercubo_estratificado) {
  Rng rng(7);
  const int n = 37;
  const Vetor lo = {0, -1, 10, 0.5, 2}, hi = {1, 1, 20, 0.6, 9};
  const auto pts = hipercubo_latino(n, lo, hi, rng);
  for (size_t j = 0; j < lo.size(); ++j) {
    std::set<int> faixas;
    for (const auto& p : pts) faixas.insert(static_cast<int>(std::floor((p[j] - lo[j]) / (hi[j] - lo[j]) * n)));
    CHECA(static_cast<int>(faixas.size()) == n);  // exatamente um ponto por faixa
    CHECA(*faixas.begin() == 0 && *faixas.rbegin() == n - 1);
  }
}

TESTE(reparo_gera_geometrias_validas) {
  for (double sinal : {1.0, -1.0})
    for (auto rep : {Representacao::Trapezoidal, Representacao::Livre}) {
      Problema pr(inst(sinal), rep, 3000);
      Rng rng(123);
      int invalidas_antes = 0, invalidas_depois = 0;
      for (int k = 0; k < 1000; ++k) {
        Vetor x(static_cast<size_t>(pr.dimensao()));
        for (size_t j = 0; j < x.size(); ++j) x[j] = uniforme(rng, pr.inferior()[j], pr.superior()[j]);
        auto ruim = [&](const Vetor& v) { for (double g : pr.g_geo(v)) if (g > 1e-12) return true; return false; };
        invalidas_antes += ruim(x);
        invalidas_depois += ruim(pr.reparar(x));
      }
      std::printf("  sinal %+.0f %-11s: inválidas antes %d, depois %d (de 1000)\n", sinal,
                  nome(rep).c_str(), invalidas_antes, invalidas_depois);
      CHECA(invalidas_depois == 0);
    }
}

static AvaliadorFuncao esfera_restrita(int orc) {
  // min Σ x_i² s.a. x_0 + x_1 >= 1 em [-5, 5]^5. Ótimo: x_0 = x_1 = 0,5, f = 0,5.
  return AvaliadorFuncao(Vetor(5, -5.0), Vetor(5, 5.0),
                         [](const Vetor& x) { double s = 0; for (double v : x) s += v * v; return s; },
                         [](const Vetor& x) { return Vetor{1.0 - x[0] - x[1]}; }, orc);
}
static AvaliadorFuncao rosenbrock_restrita(int orc) {
  // min Rosenbrock 2D s.a. x² + y² <= 2 em [-2, 2]². Ótimo: (1, 1), f = 0 (na fronteira).
  return AvaliadorFuncao(Vetor(2, -2.0), Vetor(2, 2.0),
                         [](const Vetor& x) { return 100 * std::pow(x[1] - x[0] * x[0], 2) + std::pow(1 - x[0], 2); },
                         [](const Vetor& x) { return Vetor{x[0] * x[0] + x[1] * x[1] - 2.0}; }, orc);
}

TESTE(de_converge_em_problemas_conhecidos) {
  {
    auto av = esfera_restrita(30000);
    Rng rng(1);
    Populacao pop = inicializar(av, nullptr, 25, rng);
    evolucao_diferencial(av, pop, {}, rng, av.orcamento());
    CHECA(av.melhor().viavel());
    CHECA_PERTO(av.melhor().f, 0.5, 1e-3);
    CHECA_PERTO(av.melhor_x()[0], 0.5, 1e-2);
    CHECA(av.simulacoes() <= av.orcamento());
  }
  {
    auto av = rosenbrock_restrita(20000);
    Rng rng(2);
    Populacao pop = inicializar(av, nullptr, 20, rng);
    evolucao_diferencial(av, pop, {}, rng, av.orcamento());
    CHECA(av.melhor().viavel());
    CHECA_PERTO(av.melhor().f, 0.0, 1e-3);
    CHECA(av.simulacoes() <= av.orcamento());
  }
}

TESTE(de_deterministica_e_respeita_orcamento) {
  double f[2];
  for (int k = 0; k < 2; ++k) {
    auto av = esfera_restrita(777);
    Rng rng(42);
    Populacao pop = inicializar(av, nullptr, 25, rng);
    evolucao_diferencial(av, pop, {}, rng, 500);  // parcela da DE: 500
    CHECA(av.simulacoes() <= 500);
    f[k] = av.melhor().f;
  }
  CHECA(f[0] == f[1]);
  auto a1 = esfera_restrita(100), a2 = esfera_restrita(100);
  Rng r1(9), r2(9);
  const auto p1 = inicializar(a1, nullptr, 10, r1), p2 = inicializar(a2, nullptr, 10, r2);
  CHECA(p1.x == p2.x);  // mesma semente => mesma população
}

TESTE(busca_local_converge_e_nao_piora) {
  {
    auto av = esfera_restrita(4000);
    const Vetor x0 = {1.0, 0.8, 0.3, -0.4, 0.2};
    const Avaliacao a0 = av.avaliar1(x0);
    const auto r = busca_local_simples(av, x0, a0, {0.1, 1e-6}, av.orcamento());
    CHECA(!deb_melhor(a0, r.a));
    CHECA(r.a.viavel());
    CHECA_PERTO(r.a.f, 0.5, 1e-3);
  }
  {
    // Quadrática irrestrita com ótimo interior em (1, -2, 0,5).
    AvaliadorFuncao av(Vetor(3, -5.0), Vetor(3, 5.0),
                       [](const Vetor& x) { return std::pow(x[0] - 1, 2) + 3 * std::pow(x[1] + 2, 2) + 0.5 * std::pow(x[2] - 0.5, 2); },
                       nullptr, 2000);
    const Vetor x0 = {3, 0, -1};
    const Avaliacao a0 = av.avaliar1(x0);
    const auto r = busca_local_simples(av, x0, a0, {0.1, 1e-6}, av.orcamento());
    CHECA_PERTO(r.a.f, 0.0, 1e-3);
    CHECA(av.simulacoes() <= av.orcamento());
  }
  {
    // Ponto inicial inviável: a busca reduz a violação até a viabilidade.
    auto av = esfera_restrita(3000);
    const Vetor x0 = {-1, -1, 0, 0, 0};
    const Avaliacao a0 = av.avaliar1(x0);
    CHECA(!a0.viavel());
    const auto r = busca_local_simples(av, x0, a0, {0.1, 1e-6}, av.orcamento());
    CHECA(r.a.viavel());
  }
}

TESTE(busca_aleatoria_respeita_orcamento) {
  auto av = esfera_restrita(300);
  Rng rng(5);
  busca_aleatoria(av, rng, 300);
  CHECA(av.simulacoes() == 300);
}

int main() { return roda_testes(); }
