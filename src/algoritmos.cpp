#include "aletas/algoritmos.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace aletas {

size_t Populacao::melhor() const {
  size_t b = 0;
  for (size_t i = 1; i < a.size(); ++i)
    if (deb_melhor(a[i], a[b])) b = i;
  return b;
}

std::vector<Vetor> hipercubo_latino(int n, const Vetor& lo, const Vetor& hi, Rng& rng) {
  const size_t d = lo.size();
  std::vector<Vetor> pts(static_cast<size_t>(n), Vetor(d));
  std::vector<int> perm(static_cast<size_t>(n));
  for (size_t j = 0; j < d; ++j) {
    std::iota(perm.begin(), perm.end(), 0);
    std::shuffle(perm.begin(), perm.end(), rng);
    for (int i = 0; i < n; ++i) {
      const double u = (perm[static_cast<size_t>(i)] + uniforme(rng)) / n;  // um ponto por faixa
      pts[static_cast<size_t>(i)][j] = lo[j] + u * (hi[j] - lo[j]);
    }
  }
  return pts;
}

Populacao inicializar(Avaliador& av, const Vetor* x_original, int n, Rng& rng) {
  Populacao pop;
  auto lhs = hipercubo_latino(n, av.inferior(), av.superior(), rng);
  if (x_original) pop.x.push_back(*x_original);
  const size_t inicio = x_original ? 1 : 0;
  for (size_t i = inicio; i < lhs.size(); ++i) pop.x.push_back(av.reparar(lhs[i]));
  pop.a = av.avaliar(pop.x);
  return pop;
}

int evolucao_diferencial(Avaliador& av, Populacao& pop, const ParamDE& p, Rng& rng, int limite_sims) {
  const size_t n = pop.x.size(), d = static_cast<size_t>(av.dimensao());
  const Vetor& lo = av.inferior();
  const Vetor& hi = av.superior();
  std::uniform_int_distribution<size_t> ind(0, n - 1), dim(0, d - 1);
  int geracoes = 0;
  int sem_progresso = 0;
  while (av.simulacoes() < limite_sims && !av.esgotado()) {
    std::vector<Vetor> filhos(n);
    for (size_t i = 0; i < n; ++i) {
      size_t r1, r2, r3;
      do r1 = ind(rng); while (r1 == i);
      do r2 = ind(rng); while (r2 == i || r2 == r1);
      do r3 = ind(rng); while (r3 == i || r3 == r1 || r3 == r2);
      const size_t jr = dim(rng);
      Vetor u = pop.x[i];
      for (size_t j = 0; j < d; ++j) {
        if (uniforme(rng) < p.CR || j == jr) {
          double v = pop.x[r1][j] + p.F * (pop.x[r2][j] - pop.x[r3][j]);  // rand/1
          // Fora da caixa: ponto médio entre o pai e o limite violado.
          if (v < lo[j]) v = 0.5 * (pop.x[i][j] + lo[j]);
          if (v > hi[j]) v = 0.5 * (pop.x[i][j] + hi[j]);
          u[j] = v;
        }
      }
      filhos[i] = av.reparar(u);
    }
    // Respeita a parcela de orçamento da DE: só avalia os filhos que cabem.
    std::vector<size_t> idx;
    int custo = 0;
    for (size_t i = 0; i < n; ++i) {
      const bool c = av.custa_simulacao(filhos[i]);
      if (c && av.simulacoes() + custo >= limite_sims) continue;
      custo += c ? 1 : 0;
      idx.push_back(i);
    }
    if (idx.empty()) break;
    std::vector<Vetor> lote;
    for (size_t i : idx) lote.push_back(filhos[i]);
    const auto res = av.avaliar(lote);
    for (size_t k = 0; k < idx.size(); ++k)
      if (res[k].erro != "orçamento esgotado" && !deb_melhor(pop.a[idx[k]], res[k])) {
        // Seleção: o filho substitui o pai se não for pior (Deb; empate favorece o filho).
        pop.x[idx[k]] = lote[k];
        pop.a[idx[k]] = res[k];
      }
    ++geracoes;
    sem_progresso = custo == 0 ? sem_progresso + 1 : 0;
    if (sem_progresso > 1000) break;  // só geometrias inválidas: evita laço sem custo
  }
  return geracoes;
}

ResultadoBL busca_local_simples(Avaliador& av, const Vetor& x0, const Avaliacao& a0,
                                const ParamBL& p, int limite_sims) {
  const size_t d = static_cast<size_t>(av.dimensao());
  const Vetor& lo = av.inferior();
  const Vetor& hi = av.superior();
  auto para_x = [&](const Vetor& z) {
    Vetor x(d);
    for (size_t j = 0; j < d; ++j) x[j] = lo[j] + std::clamp(z[j], 0.0, 1.0) * (hi[j] - lo[j]);
    return x;
  };
  Vetor zc(d);
  for (size_t j = 0; j < d; ++j) zc[j] = (x0[j] - lo[j]) / (hi[j] - lo[j]);
  ResultadoBL r{x0, a0, 0, ""};
  double rho = p.rho_ini;
  while (rho >= p.rho_fim && av.simulacoes() + 1 < limite_sims && !av.esgotado()) {
    // Critério escalar coerente com Deb: centro viável => f, com pontos inviáveis
    // fortemente penalizados; centro inviável => violação total.
    const bool viavel = r.a.viavel();
    auto phi = [&](const Avaliacao& a) {
      if (!viavel) return a.violacao;
      return a.viavel() ? a.f : r.a.f + 1e3 * (1.0 + a.violacao) * std::max(1.0, r.a.f);
    };
    std::vector<Vetor> lote;
    std::vector<double> passo;
    for (size_t j = 0; j < d; ++j)
      for (double s : {+1.0, -1.0}) {
        Vetor z = zc;
        z[j] = std::clamp(zc[j] + s * rho, 0.0, 1.0);
        lote.push_back(para_x(z));
        passo.push_back(z[j] - zc[j]);
      }
    if (av.simulacoes() + static_cast<int>(lote.size()) + 1 > limite_sims) break;
    const auto res = av.avaliar(lote);
    // Modelo quadrático diagonal (diferenças centrais, com passos possivelmente assimétricos).
    const double f0 = phi(r.a);
    Vetor dz(d, 0.0);
    for (size_t j = 0; j < d; ++j) {
      const double hp = passo[2 * j], hm = -passo[2 * j + 1];
      const double fp = phi(res[2 * j]), fm = phi(res[2 * j + 1]);
      if (hp <= 0 || hm <= 0) {  // encostado na caixa: passo na direção que melhora
        dz[j] = hp > 0 ? (fp < f0 ? hp : 0) : (fm < f0 ? -hm : 0);
        continue;
      }
      const double g = (fp - f0) / hp * hm / (hp + hm) + (f0 - fm) / hm * hp / (hp + hm);
      const double h = 2.0 * (fp / hp + fm / hm - f0 * (1 / hp + 1 / hm)) / (hp + hm);
      dz[j] = h > 0 ? -g / h : (g > 0 ? -rho : (g < 0 ? rho : 0.0));
      dz[j] = std::clamp(dz[j], -rho, rho);  // região de confiança (norma infinito)
    }
    Vetor zt = zc;
    for (size_t j = 0; j < d; ++j) zt[j] = std::clamp(zc[j] + dz[j], 0.0, 1.0);
    const Vetor xt = para_x(zt);
    const Avaliacao at = av.avaliar1(xt);
    // Melhor entre o passo do modelo e os pontos do estêncil.
    Vetor xb = xt;
    Avaliacao ab = at;
    for (size_t k = 0; k < lote.size(); ++k)
      if (deb_melhor(res[k], ab)) { ab = res[k]; xb = lote[k]; }
    if (deb_melhor(ab, r.a)) {
      r.x = xb;
      r.a = ab;
      for (size_t j = 0; j < d; ++j) zc[j] = (xb[j] - lo[j]) / (hi[j] - lo[j]);
    } else {
      rho *= 0.5;
    }
    ++r.iteracoes;
  }
  r.motivo = rho < p.rho_fim ? "rho_fim" : "orcamento";
  return r;
}

void busca_aleatoria(Avaliador& av, Rng& rng, int limite_sims) {
  const Vetor& lo = av.inferior();
  const Vetor& hi = av.superior();
  int sem_custo = 0;
  while (av.simulacoes() < limite_sims && !av.esgotado() && sem_custo < 1000) {
    // Lotes de até 32 amostras uniformes reparadas (avaliadas em paralelo).
    std::vector<Vetor> lote;
    int custo = 0;
    while (lote.size() < 32 && av.simulacoes() + custo < limite_sims) {
      Vetor x(lo.size());
      for (size_t j = 0; j < x.size(); ++j) x[j] = uniforme(rng, lo[j], hi[j]);
      x = av.reparar(x);
      custo += av.custa_simulacao(x) ? 1 : 0;
      lote.push_back(std::move(x));
      if (lote.size() >= 32 * 50) break;
    }
    const int antes = av.simulacoes();
    av.avaliar(lote);
    sem_custo = av.simulacoes() == antes ? sem_custo + 1 : 0;
  }
}

}  // namespace aletas
