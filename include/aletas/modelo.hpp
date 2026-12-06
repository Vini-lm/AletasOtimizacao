// Modelagem do problema: representações, restrições, massa/arrasto/flutter das aletas,
// objetivo e regras de Deb. Fórmulas documentadas em docs/MODELAGEM.md.
#pragma once
#include <limits>
#include <nlohmann/json.hpp>
#include <string>
#include <vector>

#include "aletas/geometria.hpp"

namespace aletas {

using json = nlohmann::json;
using Vetor = std::vector<double>;

enum class Representacao { Trapezoidal, Livre };
Representacao representacao_de(const std::string& s);
std::string nome(Representacao r);

// Constantes do problema (docs/DECISOES.md).
struct Config {
  double sm_min = 1.5, sm_max = 3.5;  // calibres
  double margem_flutter = 0.5;        // v_f >= (1+m) v
  double p_max_hz = 2.0;
  double fator_min = 0.5, fator_max = 1.5;  // limites relativos à aleta original
  double espessura_minima = 0.002;          // m
  double largura_minima_livre = 0.010;      // m, afastamento mínimo do contorno livre à raiz
  double comprimento_minimo_aresta_livre = 0.010;  // m
  double angulo_minimo_livre_graus = 15.0;
  int vertices_livres = 4;
};

// Dados da instância, vindos de {"cmd":"descrever"} do worker (fonte única: foguete.py).
struct Instancia {
  std::string nome;
  int n_aletas = 0;
  double raio = 0, massa = 0, cg = 0, i11 = 0, i33 = 0;
  double sinal = 1;  // +1: tail_to_nose (para a cauda = z menor); -1: nose_to_tail
  double posicao0 = 0, cr0 = 0, ct0 = 0, s0 = 0, xr0 = 0, t0 = 0, cant = 0;
  double z_cauda = 0, z_coifa_base = 0;
  double G = 0, rho = 0;
  std::vector<double> grade_mach;
  std::vector<std::pair<std::string, double>> alvos;
  json meta;
  static Instancia de_json(const std::string& nome, const json& d);
  Poligono poligono_original() const;
};

// Massa e inércias de um conjunto de n aletas (posição axial do CG em coordenadas do foguete).
struct MassaAletas {
  double m = 0, z = 0, i11_proprio = 0, i33 = 0;
};
MassaAletas massa_aletas(const Poligono& p, double t, double posicao, const Instancia& in);

// Massa, CG e inércia do foguete sem motor trocando a aleta original pela candidata.
struct AjusteMassa {
  double massa = 0, cg = 0, i11 = 0, i33 = 0;
};
AjusteMassa ajustar_massa(const Poligono& p, double t, double posicao, const Instancia& in);

// Arrasto das aletas referido a A_ref = π R² (modelo semi-empírico, docs/MODELAGEM.md).
double cf_placa(double reynolds, double mach);
double cd_bordo_ataque(double mach);  // arrasto de pressão do bordo de ataque arredondado
double cd_base(double mach);          // arrasto de base do bordo de fuga quadrado
double cd_aletas(const Poligono& p, double t, double mach, const Instancia& in);
std::vector<double> delta_cd(const Poligono& p, double t, const Instancia& in);

// Flutter (Martin / NACA TN 4197, igual ao RocketPy) com trapézio equivalente.
double mach_flutter(const Poligono& p, double t, double G, double pressao);
// Menor fator de segurança v_f/v entre a saída do trilho e o apogeu, a partir da série do voo.
double flutter_sf_min(const Poligono& p, double t, double G, const json& resp);

struct Avaliacao {
  double f = std::numeric_limits<double>::infinity();  // |h - h*|
  double violacao = std::numeric_limits<double>::infinity();
  bool simulada = false;
  bool viavel() const { return violacao <= 1e-12; }
  Vetor g;  // restrições normalizadas (<= 0 é satisfeita)
  double apogeu = 0, sm_min = 0, sm_max = 0, sm_trilho = 0, sf_flutter = 0, p_hz = 0;
  double v_max = 0, massa_aletas = 0, area = 0;
  std::string erro;
};
// Regras de Deb: true se a é estritamente melhor que b.
bool deb_melhor(const Avaliacao& a, const Avaliacao& b);

// O problema de uma instância + representação + alvo.
class Problema {
 public:
  Problema(Instancia in, Representacao rep, double alvo, Config cfg = {});
  int dimensao() const;
  const Vetor& inferior() const { return lo_; }
  const Vetor& superior() const { return hi_; }
  std::vector<std::string> nomes_variaveis() const;
  Vetor x_original() const;  // aleta original nesta representação
  Poligono vertices(const Vetor& x) const;
  double espessura(const Vetor& x) const;
  double posicao(const Vetor& x) const;  // posição do bordo de ataque da raiz (coord. do foguete)
  Vetor g_geo(const Vetor& x) const;     // restrições geométricas normalizadas
  // Monta o pedido ao worker; devolve nullopt-equivalente (json nulo) se a geometria
  // for inválida e não deve ser simulada.
  json pedido(const Vetor& x, bool passo_fino = false) const;
  Avaliacao avaliar_geometria_invalida(const Vetor& x) const;
  Avaliacao avaliar_resposta(const Vetor& x, const json& resp) const;
  Vetor limitar(Vetor x) const;  // projeta na caixa [L, U]
  // Índice da primeira variável fora de [L, U] (com folga relativa `tol`), ou -1 se todas estão
  // dentro. Os algoritmos sempre projetam na caixa; isto protege entradas manuais (`validar`).
  int fora_dos_limites(const Vetor& x, double tol = 1e-9) const;
  // Reparo de geometria inválida (docs/MODELAGEM.md): caixa, folga à raiz e ordem angular
  // dos vértices livres, envergadura, espessura e posição dentro do corpo.
  Vetor reparar(Vetor x) const;
  const Instancia& instancia() const { return in_; }
  Representacao representacao() const { return rep_; }
  double alvo() const { return alvo_; }
  const Config& config() const { return cfg_; }

 private:
  Instancia in_;
  Representacao rep_;
  double alvo_;
  Config cfg_;
  Vetor lo_, hi_;
};

}  // namespace aletas
