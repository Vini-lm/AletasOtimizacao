// Ponte C++ -> RocketPy: um conjunto de processos Python persistentes (sim/worker.py),
// cada um com a instância já carregada. Pedidos e respostas são linhas JSON em pipes.
#pragma once
#include <atomic>
#include <condition_variable>
#include <deque>
#include <functional>
#include <future>
#include <mutex>
#include <nlohmann/json.hpp>
#include <string>
#include <thread>
#include <vector>

namespace aletas {

using json = nlohmann::json;

// Um processo Python (sim/worker.py <instancia>).
class ProcessoWorker {
 public:
  ProcessoWorker(std::string instancia, std::string log);
  ~ProcessoWorker();
  ProcessoWorker(const ProcessoWorker&) = delete;
  ProcessoWorker& operator=(const ProcessoWorker&) = delete;

  // Envia uma linha e espera a resposta. Em erro de E/S ou timeout, reinicia o processo
  // e devolve {"ok": false, "erro": ...}.
  json pedir(const json& pedido, double timeout_s);

 private:
  void iniciar();
  void encerrar();
  bool ler_linha(std::string& linha, double timeout_s);

  std::string instancia_, log_;
  int pid_ = -1, fd_in_ = -1, fd_out_ = -1;
  std::string buffer_;
};

// Conjunto de K processos atendendo uma fila compartilhada (seguro entre threads).
class Simulador {
 public:
  Simulador(const std::string& instancia, int n_processos, double timeout_s = 20.0);
  ~Simulador();
  Simulador(const Simulador&) = delete;
  Simulador& operator=(const Simulador&) = delete;

  json descrever();
  json simular(const json& pedido);                              // bloqueante
  std::vector<json> simular_lote(const std::vector<json>& pedidos);  // em paralelo
  int n_processos() const { return static_cast<int>(threads_.size()); }
  // Consultar e reiniciar entre lotes, com todas as respostas recolhidas.
  void reiniciar_medicao();
  double ocupacao_workers() const;

 private:
  struct Tarefa {
    json pedido;
    std::promise<json> resposta;
  };
  void laco(int i);

  std::string instancia_;
  double timeout_s_;
  std::vector<std::unique_ptr<ProcessoWorker>> procs_;
  std::vector<std::thread> threads_;
  std::deque<Tarefa> fila_;
  std::mutex mtx_;
  std::condition_variable cv_;
  std::atomic<long long> tempo_ocupado_ns_{0};
  std::atomic<long long> inicio_primeiro_ns_{0};
  std::atomic<long long> fim_ultimo_ns_{0};
  bool parar_ = false;
};

// Caminho do interpretador Python (variável ALETAS_PYTHON ou .venv do projeto).
std::string caminho_python();
std::string raiz_projeto();

}  // namespace aletas
