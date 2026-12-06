// Teste do Wilcoxon pareado contra referências conhecidas.
#include "aletas/analise.hpp"
#include "teste.hpp"

using namespace aletas;

TESTE(wilcoxon_exemplo_darwin_scipy) {
  // Exemplo da documentação do SciPy (scipy.stats.wilcoxon): diferenças de altura de plantas
  // de Darwin. Referência: estatística 24, p bilateral exato 0,041259765625.
  const std::vector<double> d = {6, 8, 14, 16, 23, 24, 28, 29, 41, -48, 49, 56, 60, -67, 75};
  const auto r = wilcoxon_pareado(d);
  CHECA(r.n == 15);
  CHECA_PERTO(r.estatistica, 24.0, 1e-12);
  CHECA_PERTO(r.p, 0.041259765625, 1e-12);
}

TESTE(wilcoxon_casos_a_mao) {
  // Todos positivos, n = 3: W- = 0; só 1 das 8 combinações de sinais tem W+ = 6 e 1 tem W+ = 0.
  auto r = wilcoxon_pareado({1, 2, 3});
  CHECA_PERTO(r.w_mais, 6.0, 0); CHECA_PERTO(r.w_menos, 0.0, 0); CHECA_PERTO(r.p, 0.25, 1e-15);
  // Zeros são descartados.
  r = wilcoxon_pareado({0, 0, 1, 2, 3});
  CHECA(r.n == 3); CHECA_PERTO(r.p, 0.25, 1e-15);
  // Simétrico: p = 1.
  r = wilcoxon_pareado({1, -1, 2, -2});
  CHECA_PERTO(r.p, 1.0, 1e-15);
  // n = 10, todos negativos: p = 2 / 1024.
  r = wilcoxon_pareado({-1, -2, -3, -4, -5, -6, -7, -8, -9, -10});
  CHECA_PERTO(r.p, 2.0 / 1024.0, 1e-15);
  CHECA_PERTO(r.w_menos, 55.0, 0);
}

int main() { return roda_testes(); }
