// Testes da ponte C++ <-> RocketPy (lentos: abrem processos Python).
#include <chrono>
#include <cstdio>
#include <fstream>

#include "aletas/simulador.hpp"
#include "teste.hpp"

using aletas::json;

static double apogeu_validado(const std::string& inst) {
  std::ifstream f(aletas::raiz_projeto() + "/resultados/validacao_instancias.csv");
  std::string linha;
  while (std::getline(f, linha))
    if (linha.rfind(inst + ",", 0) == 0) return std::stod(linha.substr(inst.size() + 1));
  return -1;
}

TESTE(original_reproduz_validacao) {
  aletas::Simulador sim("genesis", 1);
  const double ref = apogeu_validado("genesis");
  CHECA(ref > 0);
  const json r = sim.simular(json{{"cmd", "simular"}, {"candidato", nullptr}});
  CHECA(r.value("ok", false));
  CHECA_PERTO(r["apogeu"].get<double>() / ref, 1.0, 1e-3);

  // A mesma aleta, enviada como candidata (trapezoidal e livre, com ΔCd = 0), dá o mesmo apogeu.
  const json d = sim.descrever();
  CHECA(d.value("ok", false));
  json trap = {{"tipo", "trapezoidal"}, {"span", 0.105}, {"root_chord", 0.2},
               {"tip_chord", 0.11}, {"sweep_length", 0.09}, {"posicao", 0.25}};
  json livre = {{"tipo", "livre"},
                {"pontos", {{0, 0}, {0.09, 0.105}, {0.2, 0.105}, {0.2, 0}}},
                {"posicao", 0.25}};
  for (const auto& a : {trap, livre}) {
    const json rc = sim.simular(json{{"cmd", "simular"}, {"candidato", {{"aletas", a}}}});
    CHECA(rc.value("ok", false));
    if (rc.value("ok", false)) {
      std::printf("  %s: apogeu %.2f m (ref %.2f), área %.6f m²\n", a["tipo"].get<std::string>().c_str(),
                  rc["apogeu"].get<double>(), ref, rc["area_aleta"].get<double>());
      CHECA_PERTO(rc["apogeu"].get<double>() / ref, 1.0, 1e-3);
    }
  }
}

TESTE(lote_paralelo_e_vazao) {
  const int k = 8, n = 24;
  aletas::Simulador sim("genesis", k);
  sim.reiniciar_medicao();
  CHECA(sim.ocupacao_workers() == 0.0);
  std::vector<json> pedidos(n, json{{"cmd", "simular"}, {"candidato", nullptr}});
  const auto t0 = std::chrono::steady_clock::now();
  const auto rs = sim.simular_lote(pedidos);
  const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  int ok = 0;
  for (const auto& r : rs) ok += r.value("ok", false) ? 1 : 0;
  CHECA(ok == n);
  CHECA(sim.ocupacao_workers() > 0.0);
  CHECA(sim.ocupacao_workers() <= 1.0);
  std::printf("  lote de %d simulações com %d processos: %.2f s (%.2f sim/s)\n", n, k, dt, n / dt);
}

TESTE(pedido_invalido_nao_derruba) {
  aletas::Simulador sim("genesis", 1);
  const json r = sim.simular(json{{"cmd", "inexistente"}});
  CHECA(!r.value("ok", true));
  const json r2 = sim.simular(json{{"cmd", "simular"}, {"candidato", nullptr}});
  CHECA(r2.value("ok", false));
}

int main() { return roda_testes(); }
