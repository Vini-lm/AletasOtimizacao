// Testes do COBYQA em problemas de Hock-Schittkowski (só desigualdades) de ótimo conhecido.
#include <algorithm>
#include <cmath>
#include <cstdio>

#include "aletas/cobyqa.hpp"
#include "teste.hpp"

using namespace aletas;

namespace {
struct HS {
  const char* nome;
  Vetor lo, hi, x0;
  AvaliadorFuncao::Fn f;
  AvaliadorFuncao::Gn g;  // g <= 0
  double fstar;
};

double p2(double v) { return v * v; }

std::vector<HS> problemas() {
  std::vector<HS> v;
  v.push_back({"HS12", {-10, -10}, {10, 10}, {0, 0},
               [](const Vetor& x) { return 0.5 * p2(x[0]) + p2(x[1]) - x[0] * x[1] - 7 * x[0] - 7 * x[1]; },
               [](const Vetor& x) { return Vetor{4 * p2(x[0]) + p2(x[1]) - 25}; }, -30.0});
  v.push_back({"HS21", {2, -50}, {50, 50}, {10, 10},
               [](const Vetor& x) { return 0.01 * p2(x[0]) + p2(x[1]) - 100; },
               [](const Vetor& x) { return Vetor{10 - 10 * x[0] + x[1]}; }, -99.96});
  v.push_back({"HS35", {0, 0, 0}, {10, 10, 10}, {0.5, 0.5, 0.5},
               [](const Vetor& x) {
                 return 9 - 8 * x[0] - 6 * x[1] - 4 * x[2] + 2 * p2(x[0]) + 2 * p2(x[1]) + p2(x[2]) +
                        2 * x[0] * x[1] + 2 * x[0] * x[2];
               },
               [](const Vetor& x) { return Vetor{x[0] + x[1] + 2 * x[2] - 3}; }, 1.0 / 9.0});
  v.push_back({"HS43", Vetor(4, -10.0), Vetor(4, 10.0), {0, 0, 0, 0},
               [](const Vetor& x) {
                 return p2(x[0]) + p2(x[1]) + 2 * p2(x[2]) + p2(x[3]) - 5 * x[0] - 5 * x[1] - 21 * x[2] + 7 * x[3];
               },
               [](const Vetor& x) {
                 return Vetor{p2(x[0]) + p2(x[1]) + p2(x[2]) + p2(x[3]) + x[0] - x[1] + x[2] - x[3] - 8,
                              p2(x[0]) + 2 * p2(x[1]) + p2(x[2]) + 2 * p2(x[3]) - x[0] - x[3] - 10,
                              2 * p2(x[0]) + p2(x[1]) + p2(x[2]) + 2 * x[0] - x[1] - x[3] - 5};
               },
               -44.0});
  v.push_back({"HS100", Vetor(7, -10.0), Vetor(7, 10.0), {1, 2, 0, 4, 0, 1, 1},
               [](const Vetor& x) {
                 return p2(x[0] - 10) + 5 * p2(x[1] - 12) + std::pow(x[2], 4) + 3 * p2(x[3] - 11) +
                        10 * std::pow(x[4], 6) + 7 * p2(x[5]) + std::pow(x[6], 4) - 4 * x[5] * x[6] - 10 * x[5] -
                        8 * x[6];
               },
               [](const Vetor& x) {
                 return Vetor{2 * p2(x[0]) + 3 * std::pow(x[1], 4) + x[2] + 4 * p2(x[3]) + 5 * x[4] - 127,
                              7 * x[0] + 3 * x[1] + 10 * p2(x[2]) + x[3] - x[4] - 282,
                              23 * x[0] + p2(x[1]) + 6 * p2(x[5]) - 8 * x[6] - 196,
                              4 * p2(x[0]) + p2(x[1]) - 3 * x[0] * x[1] + 2 * p2(x[2]) + 5 * x[5] - 11 * x[6]};
               },
               680.6300573});
  return v;
}
}  // namespace

TESTE(cobyqa_problemas_hock_schittkowski) {
  int passou = 0;
  const auto probs = problemas();
  for (const auto& h : probs) {
    AvaliadorFuncao av(h.lo, h.hi, h.f, h.g, 3000);
    const Avaliacao a0 = av.avaliar1(h.x0);
    const auto r = cobyqa(av, h.x0, a0, {}, av.orcamento());
    const double tol = 1e-4 * std::max(1.0, std::fabs(h.fstar));
    const bool ok = std::fabs(r.a.f - h.fstar) <= tol && r.a.violacao <= 1e-6;
    std::printf("  %-6s f = %.8f (f* = %.8f)  viol = %.2e  sims = %d  %s\n", h.nome, r.a.f, h.fstar,
                r.a.violacao, av.simulacoes(), ok ? "ok" : "FALHOU");
    passou += ok;
    CHECA(!deb_melhor(a0, r.a));
    CHECA(av.simulacoes() <= av.orcamento());
  }
  CHECA(passou >= 4);
  CHECA(passou == static_cast<int>(probs.size()));
}

TESTE(cobyqa_respeita_orcamento) {
  const auto probs = problemas();
  for (int orc : {1, 5, 20, 57}) {
    const auto& h = probs[4];
    AvaliadorFuncao av(h.lo, h.hi, h.f, h.g, orc);
    const Avaliacao a0 = av.avaliar1(h.x0);
    const auto r = cobyqa(av, h.x0, a0, {}, av.orcamento());
    CHECA(av.simulacoes() <= orc);
    CHECA(!deb_melhor(a0, r.a));
  }
  // Limite de simulações menor que o orçamento do avaliador.
  const auto& h = probs[3];
  AvaliadorFuncao av(h.lo, h.hi, h.f, h.g, 3000);
  const Avaliacao a0 = av.avaliar1(h.x0);
  cobyqa(av, h.x0, a0, {}, 100);
  CHECA(av.simulacoes() <= 100);
}

TESTE(cobyqa_nao_piora_inicial_e_viabiliza) {
  // Esfera com x0 + x1 >= 1 em [-5,5]^5, partindo de ponto inviável.
  AvaliadorFuncao av(Vetor(5, -5.0), Vetor(5, 5.0),
                     [](const Vetor& x) { double s = 0; for (double v : x) s += v * v; return s; },
                     [](const Vetor& x) { return Vetor{1.0 - x[0] - x[1]}; }, 3000);
  const Vetor x0 = {-1, -1, 0.5, 0.5, 0.5};
  const Avaliacao a0 = av.avaliar1(x0);
  CHECA(!a0.viavel());
  const auto r = cobyqa(av, x0, a0, {}, av.orcamento());
  CHECA(!deb_melhor(a0, r.a));
  CHECA(r.a.viavel());
  CHECA_PERTO(r.a.f, 0.5, 1e-4);
}

TESTE(cobyqa_ponto_invalido_nao_quebra) {
  // Região "geometricamente inválida": f infinito e g de tamanho errado para x[0] > 0,3.
  AvaliadorFuncao av(Vetor(3, 0.0), Vetor(3, 1.0),
                     [](const Vetor& x) { return x[0] > 0.3 ? INFINITY : p2(x[0] - 0.2) + p2(x[1] - 0.5) + p2(x[2] - 0.5); },
                     [](const Vetor& x) { return x[0] > 0.3 ? Vetor{} : Vetor{0.1 - x[1]}; }, 1500);
  const Vetor x0 = {0.1, 0.9, 0.9};
  const Avaliacao a0 = av.avaliar1(x0);
  const auto r = cobyqa(av, x0, a0, {}, av.orcamento());
  CHECA(r.a.viavel());
  CHECA(std::isfinite(r.a.f));
  CHECA(r.a.f < 0.02);
  CHECA(av.simulacoes() <= av.orcamento());
}

int main() { return roda_testes(); }
