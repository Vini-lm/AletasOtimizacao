// Interface comum usada pelos algoritmos: avalia lotes de soluções, controla o orçamento
// (número de simulações) e registra a convergência (melhor solução pelas regras de Deb).
#pragma once
#include <functional>
#include <memory>
#include <random>
#include <vector>

#include "aletas/modelo.hpp"

namespace aletas {

class Simulador;

struct PontoConvergencia {
  int simulacoes = 0;
  double melhor_f = 0, melhor_violacao = 0;
  bool viavel = false;
};

class Avaliador {
 public:
  explicit Avaliador(int orcamento) : orcamento_(orcamento) {}
  virtual ~Avaliador() = default;
  virtual int dimensao() const = 0;
  virtual const Vetor& inferior() const = 0;
  virtual const Vetor& superior() const = 0;
  virtual Vetor reparar(const Vetor& x) const { return x; }

  // Avalia em lote. Soluções que custariam simulação além do orçamento não são avaliadas
  // (voltam com erro "orçamento esgotado" e violação infinita).
  std::vector<Avaliacao> avaliar(const std::vector<Vetor>& xs);
  Avaliacao avaliar1(const Vetor& x) { return avaliar({x}).front(); }

  int simulacoes() const { return sims_; }
  int orcamento() const { return orcamento_; }
  int restante() const { return orcamento_ - sims_; }
  bool esgotado() const { return sims_ >= orcamento_ || chamadas_ >= 50 * orcamento_ + 1000; }
  const Vetor& melhor_x() const { return melhor_x_; }
  const Avaliacao& melhor() const { return melhor_; }
  const std::vector<PontoConvergencia>& convergencia() const { return conv_; }
  // Simulações até a melhor solução viável ter f <= limiar (-1 se nunca).
  int simulacoes_ate(double limiar) const;
  // Se avaliar x consome simulação (geometria inválida não consome).
  virtual bool custa_simulacao(const Vetor& x) const = 0;

 protected:
  virtual std::vector<Avaliacao> avaliar_bruto(const std::vector<Vetor>& xs) = 0;

 private:
  int orcamento_;
  int sims_ = 0;
  long chamadas_ = 0;
  Vetor melhor_x_;
  Avaliacao melhor_;
  std::vector<PontoConvergencia> conv_;
};

// Avaliador do problema real: geometria inválida não é simulada (não gasta orçamento).
class AvaliadorProblema : public Avaliador {
 public:
  AvaliadorProblema(const Problema& pr, Simulador& sim, int orcamento)
      : Avaliador(orcamento), pr_(pr), sim_(sim) {}
  int dimensao() const override { return pr_.dimensao(); }
  const Vetor& inferior() const override { return pr_.inferior(); }
  const Vetor& superior() const override { return pr_.superior(); }
  Vetor reparar(const Vetor& x) const override { return pr_.reparar(x); }
  const Problema& problema() const { return pr_; }

 public:
  bool custa_simulacao(const Vetor& x) const override;

 protected:
  std::vector<Avaliacao> avaliar_bruto(const std::vector<Vetor>& xs) override;

 private:
  const Problema& pr_;
  Simulador& sim_;
};

// Avaliador analítico para testes: f(x) e restrições g(x) <= 0; cada avaliação custa 1.
class AvaliadorFuncao : public Avaliador {
 public:
  using Fn = std::function<double(const Vetor&)>;
  using Gn = std::function<Vetor(const Vetor&)>;
  AvaliadorFuncao(Vetor lo, Vetor hi, Fn f, Gn g, int orcamento)
      : Avaliador(orcamento), lo_(std::move(lo)), hi_(std::move(hi)), f_(std::move(f)), g_(std::move(g)) {}
  int dimensao() const override { return static_cast<int>(lo_.size()); }
  const Vetor& inferior() const override { return lo_; }
  const Vetor& superior() const override { return hi_; }

 public:
  bool custa_simulacao(const Vetor&) const override { return true; }

 protected:
  std::vector<Avaliacao> avaliar_bruto(const std::vector<Vetor>& xs) override;

 private:
  Vetor lo_, hi_;
  Fn f_;
  Gn g_;
};

using Rng = std::mt19937_64;
double uniforme(Rng& rng, double a = 0.0, double b = 1.0);

}  // namespace aletas
