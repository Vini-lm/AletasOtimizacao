// COBYQA (Ragonneau & Zhang; Ragonneau, tese PolyU 2022): busca local sem derivadas para
// min f(x) s.a. c_i(x) <= 0 e limites de caixa, com modelos quadráticos por interpolação
// (norma de Frobenius mínima) e passos SQP de região de confiança (Byrd-Omojokun).
#pragma once
#include "aletas/algoritmos.hpp"

namespace aletas {

struct ParamCOBYQA {
  double rho_ini = 0.1, rho_fim = 1e-6;  // raio de interpolação em coordenadas normalizadas [0,1]^n
  int npt = 0;                           // pontos de interpolação; 0 => 2n+1 (limitado a [n+2, (n+1)(n+2)/2])
};

// Parte de (x0, a0), usa as restrições Avaliacao::g (c_i <= 0) e para ao atingir rho_fim ou
// `limite_sims` simulações (ou o orçamento do avaliador). Devolve a melhor solução por Deb,
// nunca pior que (x0, a0).
ResultadoBL cobyqa(Avaliador& av, const Vetor& x0, const Avaliacao& a0, const ParamCOBYQA& p, int limite_sims);

}  // namespace aletas
