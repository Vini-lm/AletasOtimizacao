// Programa principal: otimização de aletas com DE + busca local, simulando no RocketPy.
#include <chrono>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

#include "aletas/analise.hpp"
#include "aletas/avaliador.hpp"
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
            << "  aletas bench    --instancia genesis --representacao livre --corpus vetores.json\n"
            << "  aletas bench    --instancia genesis --representacao livre --amostras 256\n"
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
      if (k <= 0 || n <= 0) throw std::runtime_error("processos e n devem ser positivos");
      if (op.count("--corpus") && op.count("--amostras"))
        throw std::runtime_error("use somente --corpus ou --amostras");
      const std::string inst = get("--instancia", "genesis");
      const auto inicio = std::chrono::steady_clock::now();
      Simulador sim(inst, k);
      const double inicializacao_s =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - inicio).count();
      if (op.count("--corpus") || op.count("--amostras")) {
        const Instancia in = Instancia::de_json(inst, sim.descrever());
        const Problema pr(in, representacao_de(get("--representacao", "trapezoidal")),
                          in.alvos.at(std::stoul(get("--alvo", "0"))).second);
        std::vector<Vetor> xs;
        if (op.count("--corpus")) {
          std::ifstream arquivo(get("--corpus"));
          if (!arquivo) throw std::runtime_error("não foi possível abrir o corpus");
          xs = json::parse(arquivo).get<std::vector<Vetor>>();
        } else {
          const int amostras = std::stoi(get("--amostras"));
          if (amostras < 1) throw std::runtime_error("amostras deve ser positivo");
          xs.push_back(pr.x_original());
          Rng rng(20261206);
          for (int i = 0; i < amostras; ++i) {
            Vetor x(pr.dimensao());
            for (size_t j = 0; j < x.size(); ++j)
              x[j] = uniforme(rng, pr.inferior()[j], pr.superior()[j]);
            x = pr.reparar(x);
            if (!pr.pedido(x).is_null()) xs.push_back(std::move(x));
          }
        }
        if (xs.empty()) throw std::runtime_error("corpus vazio");
        const bool passo_fino = get("--passo-fino", "0") == "1";
        const bool reparar = get("--reparar", "0") == "1";
        std::vector<json> pedidos;
        pedidos.reserve(xs.size());
        for (auto& x : xs) {
          if (static_cast<int>(x.size()) != pr.dimensao())
            throw std::runtime_error("dimensão inválida no corpus");
          auto pedido = pr.pedido(x, passo_fino);
          if (reparar && (pedido.is_null() || pr.fora_dos_limites(x) >= 0)) {
            x = pr.reparar(x);
            pedido = pr.pedido(x, passo_fino);
          }
          if (pr.fora_dos_limites(x) >= 0)
            throw std::runtime_error("vetor do corpus fora dos limites");
          if (pedido.is_null()) throw std::runtime_error("geometria inválida no corpus");
          pedido["semente_ruido"] = 20261206;
          pedidos.push_back(std::move(pedido));
        }
        const int aquecimentos = std::stoi(get("--aquecimentos", "1"));
        if (aquecimentos < 0) throw std::runtime_error("aquecimentos deve ser não negativo");
        const std::vector<json> aquecer(static_cast<size_t>(k), pedidos.front());
        for (int i = 0; i < aquecimentos; ++i)
          for (const auto& r : sim.simular_lote(aquecer))
            if (!r.value("ok", false)) throw std::runtime_error("falha no aquecimento");
        sim.reiniciar_medicao();
        const auto t0 = std::chrono::steady_clock::now();
        const auto respostas = sim.simular_lote(pedidos);
        const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        json casos = json::array();
        size_t falhas = 0;
        for (size_t i = 0; i < xs.size(); ++i) {
          const auto& r = respostas[i];
          const auto a = pr.avaliar_resposta(xs[i], r);
          falhas += !r.value("ok", false);
          casos.push_back({{"x", xs[i]}, {"ok", r.value("ok", false)}, {"erro", a.erro},
                           {"pre_triagem", r.value("pre_triagem", false)},
                           {"tempo_s", r.value("tempo_s", 0.0)}, {"viavel", a.viavel()},
                           {"g", a.g}, {"violacao", a.violacao}, {"f", a.f},
                           {"sm_trilho_ok", a.sm_trilho >= pr.config().sm_min},
                           {"apogeu", a.apogeu}, {"t_apogeu", r.value("t_apogeu", 0.0)},
                           {"t_trilho", r.value("t_trilho", 0.0)},
                           {"eventos_paraquedas", r.value("eventos_paraquedas", json::array())}});
        }
        std::cout << json{{"inicializacao_s", inicializacao_s}, {"tempo_s", dt},
                          {"ocupacao", sim.ocupacao_workers()},
                          {"pedidos_por_s", xs.size() / dt}, {"falhas", falhas},
                          {"casos", std::move(casos)}}.dump() << '\n';
        return falhas == 0 ? 0 : 1;
      }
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
