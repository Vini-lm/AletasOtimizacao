// Análise estatística dos experimentos (etapa 14): resumo por método, teste de Wilcoxon
// pareado por semente e tabelas/curvas para o relatório.
#pragma once
#include <string>
#include <vector>

namespace aletas {

struct ResultadoWilcoxon {
  int n = 0;            // pares com diferença não nula
  double w_mais = 0;    // soma dos postos das diferenças positivas
  double w_menos = 0;   // soma dos postos das diferenças negativas
  double estatistica = 0;  // min(W+, W-)
  double p = 1;         // bilateral, exato (enumeração dos 2^n sinais; postos médios em empates)
};
// Diferenças d_i = a_i - b_i; zeros são descartados (Wilcoxon).
ResultadoWilcoxon wilcoxon_pareado(const std::vector<double>& d);

struct ConfigExperimento;
// Lê resultados/experimentos/<nome>/resumo.csv e convergência; grava resultados/analise/<nome>/
// e relatorio/dados/<nome>/ (tabelas .tex e curvas .csv).
void analisar(const ConfigExperimento& cfg);

}  // namespace aletas
