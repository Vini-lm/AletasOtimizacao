// Algoritmos: inicialização (hipercubo latino), evolução diferencial, busca local
// simplificada e busca aleatória. Todos usam a interface Avaliador e as regras de Deb.
#pragma once

#include <string>
#include <vector>

#include "aletas/avaliador.hpp"

namespace aletas {

struct Populacao {
  std::vector<Vetor> x;
  std::vector<Avaliacao> a;
  size_t melhor() const;  // índice do melhor pelas regras de Deb
};

// N pontos por hipercubo latino em [lo, hi]: cada variável dividida em N faixas, um ponto por faixa.
std::vector<Vetor> hipercubo_latino(int n, const Vetor& lo, const Vetor& hi, Rng& rng);

// Etapa 1: N pontos LHS; se x_original for dado, ele substitui o primeiro ponto para
// comparar as populações com e sem a aleta original usando os mesmos pontos aleatórios.
Populacao inicializar(Avaliador& av, const Vetor* x_original, int n, Rng& rng);

struct ParamDE {
  double F = 0.5, CR = 0.9;
};
// Etapa 3: DE/rand/1/bin com seleção por Deb, até `limite_sims` simulações (ou o orçamento).
// Devolve o número de gerações completadas.
int evolucao_diferencial(Avaliador& av, Populacao& pop, const ParamDE& p, Rng& rng, int limite_sims);

struct ParamBL {
  double rho_ini = 0.1, rho_fim = 1e-3;  // raio em coordenadas normalizadas [0,1]^D
};
// Etapa 4 (versão simplificada): região de confiança sem derivadas com modelo quadrático
// diagonal (estêncil ±ρ e_i) do critério de Deb; raio cai pela metade sem melhora.
struct ResultadoBL {
  Vetor x;
  Avaliacao a;
  int iteracoes = 0;
  std::string motivo;  // por que parou: "orcamento", "rho_fim", "degenerado", ...
};
ResultadoBL busca_local_simples(Avaliador& av, const Vetor& x0, const Avaliacao& a0,
                                const ParamBL& p, int limite_sims);

// Linha de base: amostras uniformes (reparadas) até o orçamento.
void busca_aleatoria(Avaliador& av, Rng& rng, int limite_sims);

}  // namespace aletas
