// Mini-framework de testes (sem dependências externas).
// Uso: TESTE(nome) { CHECA(cond); CHECA_PERTO(a, b, tol); }  e  int main() { return roda_testes(); }
#pragma once
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

namespace teste {
struct Caso { std::string nome; std::function<void()> f; };
inline std::vector<Caso>& casos() { static std::vector<Caso> v; return v; }
inline int& falhas() { static int n = 0; return n; }
struct Registro { Registro(const char* n, std::function<void()> f) { casos().push_back({n, std::move(f)}); } };
}  // namespace teste

#define TESTE_CONCAT2(a, b) a##b
#define TESTE_CONCAT(a, b) TESTE_CONCAT2(a, b)
#define TESTE(nome)                                                              \
  static void nome();                                                            \
  static teste::Registro TESTE_CONCAT(reg_, nome)(#nome, nome);                  \
  static void nome()
#define CHECA(cond)                                                              \
  do {                                                                           \
    if (!(cond)) {                                                               \
      ++teste::falhas();                                                         \
      std::cerr << __FILE__ << ":" << __LINE__ << ": falhou: " #cond "\n";       \
    }                                                                            \
  } while (0)
#define CHECA_PERTO(a, b, tol)                                                   \
  do {                                                                           \
    const double va_ = (a), vb_ = (b);                                           \
    if (!(std::fabs(va_ - vb_) <= (tol))) {                                      \
      ++teste::falhas();                                                         \
      std::cerr << __FILE__ << ":" << __LINE__ << ": " #a " = " << va_           \
                << " != " #b " = " << vb_ << " (tol " << (tol) << ")\n";         \
    }                                                                            \
  } while (0)

inline int roda_testes() {
  for (auto& c : teste::casos()) {
    const int antes = teste::falhas();
    c.f();
    std::cout << (teste::falhas() == antes ? "[ ok ] " : "[FALHA] ") << c.nome << "\n";
  }
  std::cout << teste::casos().size() << " casos, " << teste::falhas() << " falhas\n";
  return teste::falhas() == 0 ? 0 : 1;
}
