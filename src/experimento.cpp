#include "aletas/experimento.hpp"

#include <atomic>
#include <chrono>
#include <cmath>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <thread>

#include "aletas/algoritmos.hpp"
#include "aletas/avaliador.hpp"
#include "aletas/exportar.hpp"
#include "aletas/simulador.hpp"
#if __has_include("aletas/cobyqa.hpp")
#include "aletas/cobyqa.hpp"
#define ALETAS_TEM_COBYQA 1
#endif

namespace aletas {

namespace fs = std::filesystem;

ConfigExperimento ConfigExperimento::ler(const std::string& arquivo) {
  std::ifstream f(arquivo);
  if (!f) throw std::runtime_error("não abriu " + arquivo);
  const json j = json::parse(f);
  ConfigExperimento c;
  c.nome = j.at("nome").get<std::string>();
  c.instancias = j.at("instancias").get<std::vector<std::string>>();
  c.representacoes = j.at("representacoes").get<std::vector<std::string>>();
  c.metodos = j.at("metodos").get<std::vector<std::string>>();
  c.sementes = j.at("sementes").get<std::vector<int>>();
  c.orcamento = j.value("orcamento", c.orcamento);
  c.fracao_busca_local = j.value("fracao_busca_local", c.fracao_busca_local);
  c.processos = j.value("processos", c.processos);
  c.execucoes_paralelas = j.value("execucoes_paralelas", c.execucoes_paralelas);
  c.intercalar_metodos = j.value("intercalar_metodos", c.intercalar_metodos);
  c.indice_alvo = j.value("indice_alvo", c.indice_alvo);
  c.F = j.value("F", c.F);
  c.CR = j.value("CR", c.CR);
  c.fator_populacao = j.value("fator_populacao", c.fator_populacao);
  c.incluir_aleta_original = j.value("incluir_aleta_original", c.incluir_aleta_original);
  return c;
}

std::string ConfigExperimento::dir_saida() const {
  return raiz_projeto() + "/resultados/experimentos/" + nome;
}

std::vector<std::string> metodos_disponiveis() {
  std::vector<std::string> m = {"original", "aleatoria", "de", "de_bl"};
#ifdef ALETAS_TEM_COBYQA
  m.push_back("de_cobyqa");
  m.push_back("de_cobyqa_bl");
  m.push_back("de_bl_cobyqa");
#endif
  return m;
}

namespace {

const char* kCabecalho =
    "instancia,representacao,metodo,semente,alvo_m,orcamento,simulacoes,f_m,erro_pct,viavel,"
    "violacao,apogeu_m,sm_trilho,sm_min,sm_max,sf_flutter,massa_aletas_kg,area_m2,"
    "sims_ate_1pct,tempo_s,x";

std::string chave(const std::string& i, const std::string& r, const std::string& m, int s) {
  return i + "|" + r + "|" + m + "|" + std::to_string(s);
}

std::vector<std::string> separar(const std::string& s, char c) {
  std::vector<std::string> v;
  std::stringstream ss(s);
  std::string t;
  while (std::getline(ss, t, c)) v.push_back(t);
  return v;
}

struct Tarefa {
  std::string rep, metodo;
  int semente;
};

std::string executar(const Problema& pr, Simulador& sim, const Tarefa& t,
                     const ConfigExperimento& cfg, const std::string& dir_conv) {
  const auto t0 = std::chrono::steady_clock::now();
  const bool original = t.metodo == "original";
  AvaliadorProblema av(pr, sim, original ? 1 : cfg.orcamento);
  Rng rng(static_cast<uint64_t>(t.semente));  // mesma semente => mesma população inicial
  const Vetor x0 = pr.x_original();
  const int n = cfg.fator_populacao * pr.dimensao();
  const int b = cfg.orcamento;
  const int b_de = b - static_cast<int>(std::lround(cfg.fracao_busca_local * b));
  if (original) {
    av.avaliar1(x0);
  } else if (t.metodo == "aleatoria") {
    busca_aleatoria(av, rng, b);
  } else {
    const Vetor* x_original = cfg.incluir_aleta_original ? &x0 : nullptr;
    Populacao pop = inicializar(av, x_original, n, rng);
    evolucao_diferencial(av, pop, {cfg.F, cfg.CR}, rng, t.metodo == "de" ? b : b_de);
    std::string motivo;
    if (t.metodo == "de_bl") {
      motivo = busca_local_simples(av, av.melhor_x(), av.melhor(), {}, b).motivo;
#ifdef ALETAS_TEM_COBYQA
    } else if (t.metodo == "de_cobyqa") {
      motivo = cobyqa(av, av.melhor_x(), av.melhor(), {}, b).motivo;
    } else if (t.metodo == "de_cobyqa_bl") {
      const std::string motivo_cobyqa = cobyqa(av, av.melhor_x(), av.melhor(), {}, b).motivo;
      std::string motivo_bl;
      if (av.simulacoes() < b)
        motivo_bl = busca_local_simples(av, av.melhor_x(), av.melhor(), {}, b).motivo;
      motivo = "cobyqa:" + motivo_cobyqa + ";bl:" + (motivo_bl.empty() ? "sem_orcamento" : motivo_bl);
    } else if (t.metodo == "de_bl_cobyqa") {
      const std::string motivo_bl = busca_local_simples(av, av.melhor_x(), av.melhor(), {}, b).motivo;
      std::string motivo_cobyqa;
      if (av.simulacoes() < b)
        motivo_cobyqa = cobyqa(av, av.melhor_x(), av.melhor(), {}, b).motivo;
      motivo = "bl:" + motivo_bl + ";cobyqa:" +
               (motivo_cobyqa.empty() ? "sem_orcamento" : motivo_cobyqa);
#endif
    } else if (t.metodo != "de") {
      throw std::runtime_error("método desconhecido: " + t.metodo);
    }
    if (!motivo.empty())  // diagnóstico no log: a busca local pode convergir antes do orçamento
      std::cerr << "  " << pr.instancia().nome << " " << t.rep << " " << t.metodo << " s" << t.semente
                << ": busca local parou por " << motivo << " com " << av.simulacoes()
                << " simulações\n";
  }
  const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  const Avaliacao& a = av.melhor();
  const Vetor& x = av.melhor_x();
  // Convergência: simulações x melhor solução (Deb).
  std::ofstream cv(dir_conv + "/" + pr.instancia().nome + "_" + t.rep + "_" + t.metodo + "_" +
                   std::to_string(t.semente) + ".csv");
  cv << "simulacoes,melhor_f,melhor_violacao,viavel\n" << std::setprecision(10);
  for (const auto& p : av.convergencia())
    cv << p.simulacoes << "," << p.melhor_f << "," << p.melhor_violacao << "," << p.viavel << "\n";
  std::ostringstream s;
  s << std::setprecision(10) << pr.instancia().nome << "," << t.rep << "," << t.metodo << ","
    << t.semente << "," << pr.alvo() << "," << (original ? 1 : b) << "," << av.simulacoes() << ","
    << a.f << "," << 100.0 * a.f / pr.alvo() << "," << (a.viavel() ? 1 : 0) << "," << a.violacao
    << "," << a.apogeu << "," << a.sm_trilho << "," << a.sm_min << "," << a.sm_max << ","
    << a.sf_flutter << "," << a.massa_aletas << "," << a.area << ","
    << av.simulacoes_ate(0.01 * pr.alvo()) << "," << dt << ",";
  s << std::setprecision(std::numeric_limits<double>::max_digits10);
  for (size_t i = 0; i < x.size(); ++i) s << (i ? ";" : "") << x[i];
  return s.str();
}

}  // namespace

void rodar_experimento(const ConfigExperimento& cfg) {
  const std::string dir = cfg.dir_saida();
  const std::string dir_conv = dir + "/convergencia";
  fs::create_directories(dir_conv);
  const std::string arq = dir + "/resumo.csv";
  // Retomada segura: os parâmetros que mudam o resultado ficam gravados na pasta; retomar com
  // valores diferentes misturaria execuções incompatíveis no mesmo resumo.csv.
  const json params = {{"orcamento", cfg.orcamento},   {"fracao_busca_local", cfg.fracao_busca_local},
                       {"indice_alvo", cfg.indice_alvo}, {"F", cfg.F},
                       {"CR", cfg.CR},                 {"fator_populacao", cfg.fator_populacao},
                       {"incluir_aleta_original", cfg.incluir_aleta_original}};
  const std::string arq_params = dir + "/parametros.json";
  if (fs::exists(arq_params)) {
    std::ifstream f(arq_params);
    const json antigo = json::parse(f);
    if (antigo != params)
      throw std::runtime_error("parâmetros diferentes dos gravados em " + arq_params + " (" + antigo.dump() +
                               "); use outro \"nome\" no experimento");
  } else {
    std::ofstream(arq_params) << params.dump(2) << "\n";
  }
  std::set<std::string> feitas;
  if (fs::exists(arq)) {
    std::ifstream f(arq);
    std::string l;
    std::getline(f, l);
    while (std::getline(f, l)) {
      const auto c = separar(l, ',');
      if (c.size() > 3) feitas.insert(chave(c[0], c[1], c[2], std::stoi(c[3])));
    }
  } else {
    std::ofstream(arq) << kCabecalho << "\n";
  }
  std::mutex mtx;
  for (const auto& inst : cfg.instancias) {
    std::vector<Tarefa> tarefas;
    for (const auto& rep : cfg.representacoes)
      for (const auto& met : cfg.metodos) {
        if (met == "original") {  // determinístico: uma execução (semente 0)
          if (!feitas.count(chave(inst, rep, met, 0))) tarefas.push_back({rep, met, 0});
          continue;
        }
        for (int s : cfg.sementes)
          if (!feitas.count(chave(inst, rep, met, s))) tarefas.push_back({rep, met, s});
      }
    if (tarefas.empty()) continue;
    if (cfg.intercalar_metodos) {
      std::map<std::string, std::deque<Tarefa>> por_metodo;
      for (auto& t : tarefas) {
        auto& fila = por_metodo[t.metodo];
        fila.push_back(std::move(t));
      }
      size_t i = 0;
      while (i < tarefas.size()) {
        for (const auto& metodo : cfg.metodos) {
          auto& fila = por_metodo[metodo];
          if (fila.empty()) continue;
          tarefas[i++] = std::move(fila.front());
          fila.pop_front();
        }
      }
    }
    std::cout << "[" << inst << "] " << tarefas.size() << " execuções pendentes" << std::endl;
    Simulador sim(inst, cfg.processos);
    const Instancia in = Instancia::de_json(inst, sim.descrever());
    const double alvo = in.alvos.at(static_cast<size_t>(cfg.indice_alvo)).second;
    std::map<std::string, Problema> problemas;
    for (const auto& rep : cfg.representacoes)
      problemas.emplace(rep, Problema(in, representacao_de(rep), alvo));
    std::atomic<size_t> prox{0};
    std::atomic<int> concluidas{0};
    std::vector<std::thread> ths;
    sim.reiniciar_medicao();
    const auto inicio = std::chrono::steady_clock::now();
    for (int k = 0; k < std::max(1, cfg.execucoes_paralelas); ++k)
      ths.emplace_back([&] {
        for (size_t i = prox++; i < tarefas.size(); i = prox++) {
          const Tarefa& t = tarefas[i];
          std::string linha;
          try {
            linha = executar(problemas.at(t.rep), sim, t, cfg, dir_conv);
          } catch (const std::exception& e) {
            std::lock_guard<std::mutex> g(mtx);
            std::cerr << "erro em " << chave(inst, t.rep, t.metodo, t.semente) << ": " << e.what() << "\n";
            continue;
          }
          std::lock_guard<std::mutex> g(mtx);
          std::ofstream(arq, std::ios::app) << linha << "\n";
          const auto c = separar(linha, ',');
          std::cout << "  [" << ++concluidas << "/" << tarefas.size() << "] " << inst << " " << t.rep
                    << " " << t.metodo << " s" << t.semente << ": erro " << c[7] << " m, viável "
                    << c[9] << ", " << c[19] << " s" << std::endl;
        }
      });
    for (auto& t : ths) t.join();
    const double duracao = std::chrono::duration<double>(std::chrono::steady_clock::now() - inicio).count();
    std::cout << "[" << inst << "] tempo_s=" << duracao << " ocupacao_workers="
              << sim.ocupacao_workers()
              << std::endl;
  }
}

void exportar_melhores(const ConfigExperimento& cfg, const std::string& metodo) {
  std::ifstream f(cfg.dir_saida() + "/resumo.csv");
  if (!f) throw std::runtime_error("resumo.csv não encontrado; rode o experimento antes");
  std::string l;
  std::getline(f, l);
  // melhor linha por (instância, representação), pelas regras de Deb
  std::map<std::pair<std::string, std::string>, std::pair<Avaliacao, std::string>> melhor;
  while (std::getline(f, l)) {
    const auto c = separar(l, ',');
    if (c.size() < 21 || c[2] == "original" || (!metodo.empty() && c[2] != metodo)) continue;
    Avaliacao a;
    a.f = std::stod(c[7]);
    a.violacao = c[9] == "1" ? 0.0 : std::max(1e-9, std::stod(c[10]));
    const auto k = std::make_pair(c[0], c[1]);
    if (!melhor.count(k) || deb_melhor(a, melhor[k].first)) melhor[k] = {a, c[20]};
  }
  const std::string base = raiz_projeto() + "/resultados/aletas";
  fs::create_directories(base);
  std::ofstream resumo(base + "/validacao.csv");
  resumo << "instancia,representacao,origem,apogeu_m,erro_m,erro_pct,viavel,sm_trilho,sm_min,"
            "sm_max,sf_flutter,sf_flutter_rocketpy,massa_aletas_kg,area_m2,area_rocketpy_m2,criterios_ok\n";
  std::map<std::string, std::unique_ptr<Simulador>> sims;
  for (const auto& [k, v] : melhor) {
    const auto& [inst, rep] = k;
    if (!sims.count(inst)) sims[inst] = std::make_unique<Simulador>(inst, 1);
    Simulador& sim = *sims[inst];
    const Instancia in = Instancia::de_json(inst, sim.descrever());
    const Problema pr(in, representacao_de(rep), in.alvos.at(static_cast<size_t>(cfg.indice_alvo)).second);
    Vetor x;
    for (const auto& t : separar(v.second, ';')) x.push_back(std::stod(t));
    for (const std::string origem : {"original", "otimizada"}) {
      const Vetor xx = origem == "original" ? pr.x_original() : x;
      const Validacao val = validar(pr, sim, xx);
      const std::string dir = base + "/" + inst + "_" + rep + "_" + origem;
      exportar_aleta(pr, xx, val, dir);
      const bool ok = val.sm_trilho_ok && val.sm_voo_ok && val.flutter_ok && val.rolamento_ok && val.erro_1pct_ok;
      resumo << std::setprecision(8) << inst << "," << rep << "," << origem << "," << val.a.apogeu
             << "," << val.a.f << "," << 100 * val.a.f / pr.alvo() << "," << val.a.viavel() << ","
             << val.a.sm_trilho << "," << val.a.sm_min << "," << val.a.sm_max << ","
             << val.a.sf_flutter << "," << val.resposta.value("rocketpy_flutter_sf_min", NAN)
             << "," << val.a.massa_aletas << "," << val.a.area << ","
             << val.resposta.value("area_aleta", NAN) << "," << ok << "\n";
      std::cout << "  exportada " << dir << " (apogeu " << val.a.apogeu << " m, viável "
                << val.a.viavel() << ")" << std::endl;
    }
  }
}

}  // namespace aletas
