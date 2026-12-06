// Programa principal: otimização de aletas com DE + busca local, simulando no RocketPy.
#include <chrono>
#include <cstring>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

#include "aletas/analise.hpp"
#include "aletas/experimento.hpp"
#include "aletas/exportar.hpp"
#include "aletas/simulador.hpp"
#include "aletas/versao.hpp"

using namespace aletas;

static void uso() {
  std::cout << "aletas " << kVersao << " - otimização de aletas (DCC136)\n\n"
            << "Uso:\n"
            << "  aletas rodar    --config experimentos/<arq>.json\n"
            << "  aletas exportar --config experimentos/<arq>.json [--metodo de_bl]\n"
            << "  aletas validar  --instancia genesis --representacao livre --x \"v1;v2;...\" [--saida dir]\n"
            << "  aletas original --instancia genesis --representacao trapezoidal [--saida dir]\n"
            << "  aletas bench    --instancia genesis [--processos 8] [--n 48]\n"
            << "  aletas analisar --config experimentos/<arq>.json\n"
            << "Métodos disponíveis:";
  for (const auto& m : metodos_disponiveis()) std::cout << " " << m;
  std::cout << "\n";
}

int main(int argc, char** argv) {
  if (argc < 2 || !std::strcmp(argv[1], "--help") || !std::strcmp(argv[1], "-h")) {
    uso();
    return argc < 2 ? 1 : 0;
  }
  const std::string cmd = argv[1];
  std::map<std::string, std::string> op;
  for (int i = 2; i + 1 < argc; i += 2) op[argv[i]] = argv[i + 1];
  auto get = [&](const std::string& k, const std::string& padrao = "") {
    return op.count(k) ? op[k] : padrao;
  };
  try {
    if (cmd == "rodar") {
      rodar_experimento(ConfigExperimento::ler(get("--config")));
    } else if (cmd == "exportar") {
      exportar_melhores(ConfigExperimento::ler(get("--config")), get("--metodo"));
    } else if (cmd == "validar" || cmd == "original") {
      const std::string inst = get("--instancia", "genesis");
      Simulador sim(inst, 1);
      const Instancia in = Instancia::de_json(inst, sim.descrever());
      const Problema pr(in, representacao_de(get("--representacao", "trapezoidal")),
                        in.alvos.at(std::stoul(get("--alvo", "0"))).second);
      Vetor x = pr.x_original();
      if (cmd == "validar") {
        x.clear();
        std::stringstream ss(get("--x"));
        std::string t;
        while (std::getline(ss, t, ';')) x.push_back(std::stod(t));
        if (static_cast<int>(x.size()) != pr.dimensao())
          throw std::runtime_error("--x precisa de " + std::to_string(pr.dimensao()) + " valores");
        if (const int i = pr.fora_dos_limites(x); i >= 0) {
          const auto k = static_cast<size_t>(i);
          throw std::runtime_error("--x fora dos limites: " + pr.nomes_variaveis()[k] + " = " +
                                   std::to_string(x[k]) + " (faixa [" + std::to_string(pr.inferior()[k]) +
                                   ", " + std::to_string(pr.superior()[k]) + "])");
        }
      }
      const Validacao v = validar(pr, sim, x);
      std::cout << v.para_json().dump(2) << "\n";
      if (op.count("--saida")) exportar_aleta(pr, x, v, get("--saida"));
    } else if (cmd == "bench") {
      const int k = std::stoi(get("--processos", "8")), n = std::stoi(get("--n", "48"));
      Simulador sim(get("--instancia", "genesis"), k);
      std::vector<json> ped(static_cast<size_t>(n), json{{"cmd", "simular"}, {"candidato", nullptr}});
      const auto t0 = std::chrono::steady_clock::now();
      const auto r = sim.simular_lote(ped);
      const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      std::cout << "processos=" << k << " simulacoes=" << n << " tempo_s=" << dt
                << " sim_por_s=" << n / dt << "\n";
    } else if (cmd == "analisar") {
      analisar(ConfigExperimento::ler(get("--config")));
    } else {
      uso();
      return 1;
    }
  } catch (const std::exception& e) {
    std::cerr << "erro: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
