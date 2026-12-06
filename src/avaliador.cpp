#include "aletas/avaliador.hpp"

#include <algorithm>
#include <cmath>

#include "aletas/simulador.hpp"

namespace aletas {

double uniforme(Rng& rng, double a, double b) {
  return std::uniform_real_distribution<double>(a, b)(rng);
}

std::vector<Avaliacao> Avaliador::avaliar(const std::vector<Vetor>& xs) {
  // Seleciona, na ordem, as soluções que cabem no orçamento.
  std::vector<size_t> idx;
  int custo = 0;
  std::vector<Avaliacao> out(xs.size());
  for (size_t i = 0; i < xs.size(); ++i) {
    const bool custa = custa_simulacao(xs[i]);
    if (custa && sims_ + custo >= orcamento_) {
      out[i].erro = "orçamento esgotado";
      continue;
    }
    custo += custa ? 1 : 0;
    idx.push_back(i);
  }
  std::vector<Vetor> sel;
  sel.reserve(idx.size());
  for (size_t i : idx) sel.push_back(xs[i]);
  const std::vector<Avaliacao> res = avaliar_bruto(sel);
  for (size_t k = 0; k < idx.size(); ++k) {
    const size_t i = idx[k];
    out[i] = res[k];
    ++chamadas_;
    if (res[k].simulada) ++sims_;
    if (melhor_x_.empty() || deb_melhor(res[k], melhor_)) {
      melhor_ = res[k];
      melhor_x_ = xs[i];
    }
    if (res[k].simulada) conv_.push_back({sims_, melhor_.f, melhor_.violacao, melhor_.viavel()});
  }
  return out;
}

int Avaliador::simulacoes_ate(double limiar) const {
  for (const auto& p : conv_)
    if (p.viavel && p.melhor_f <= limiar) return p.simulacoes;
  return -1;
}

bool AvaliadorProblema::custa_simulacao(const Vetor& x) const {
  for (double g : pr_.g_geo(x))
    if (g > 1e-12) return false;
  return true;
}

std::vector<Avaliacao> AvaliadorProblema::avaliar_bruto(const std::vector<Vetor>& xs) {
  std::vector<Avaliacao> out(xs.size());
  std::vector<json> pedidos;
  std::vector<size_t> idx;
  for (size_t i = 0; i < xs.size(); ++i) {
    json p = pr_.pedido(xs[i]);
    if (p.is_null()) {
      out[i] = pr_.avaliar_geometria_invalida(xs[i]);
    } else {
      pedidos.push_back(std::move(p));
      idx.push_back(i);
    }
  }
  const std::vector<json> resp = sim_.simular_lote(pedidos);
  for (size_t k = 0; k < idx.size(); ++k) out[idx[k]] = pr_.avaliar_resposta(xs[idx[k]], resp[k]);
  return out;
}

std::vector<Avaliacao> AvaliadorFuncao::avaliar_bruto(const std::vector<Vetor>& xs) {
  std::vector<Avaliacao> out;
  out.reserve(xs.size());
  for (const auto& x : xs) {
    Avaliacao a;
    a.simulada = true;
    a.f = f_(x);
    a.g = g_ ? g_(x) : Vetor{};
    a.violacao = 0;
    for (double g : a.g) a.violacao += std::max(0.0, g);
    out.push_back(std::move(a));
  }
  return out;
}

}  // namespace aletas
