#include "aletas/simulador.hpp"

#include <fcntl.h>
#include <poll.h>
#include <signal.h>
#include <sys/wait.h>
#include <unistd.h>

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>

namespace aletas {

std::string raiz_projeto() {
  if (const char* r = std::getenv("ALETAS_RAIZ")) return r;
  return ALETAS_RAIZ;
}

std::string caminho_python() {
  if (const char* p = std::getenv("ALETAS_PYTHON")) return p;
  return raiz_projeto() + "/.venv/bin/python";
}

ProcessoWorker::ProcessoWorker(std::string instancia, std::string log)
    : instancia_(std::move(instancia)), log_(std::move(log)) {
  iniciar();
}

ProcessoWorker::~ProcessoWorker() { encerrar(); }

void ProcessoWorker::iniciar() {
  int p_in[2], p_out[2];
  if (pipe(p_in) != 0 || pipe(p_out) != 0) throw std::runtime_error("pipe falhou");
  const std::string py = caminho_python();
  const std::string script = raiz_projeto() + "/sim/worker.py";
  std::filesystem::create_directories(std::filesystem::path(log_).parent_path());
  pid_ = fork();
  if (pid_ < 0) throw std::runtime_error("fork falhou");
  if (pid_ == 0) {  // processo filho
    dup2(p_in[0], STDIN_FILENO);
    dup2(p_out[1], STDOUT_FILENO);
    const int fd_log = open(log_.c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
    if (fd_log >= 0) dup2(fd_log, STDERR_FILENO);
    close(p_in[0]); close(p_in[1]); close(p_out[0]); close(p_out[1]);
    setenv("OMP_NUM_THREADS", "1", 1);  // cada processo usa um núcleo
    setenv("OPENBLAS_NUM_THREADS", "1", 1);
    setenv("MPLBACKEND", "Agg", 1);
    execl(py.c_str(), py.c_str(), script.c_str(), instancia_.c_str(), static_cast<char*>(nullptr));
    _exit(127);
  }
  close(p_in[0]);
  close(p_out[1]);
  fd_in_ = p_in[1];
  fd_out_ = p_out[0];
  buffer_.clear();
  std::string linha;
  if (!ler_linha(linha, 300.0)) throw std::runtime_error("worker não respondeu: " + instancia_);
  const json r = json::parse(linha);
  if (!r.value("ok", false))
    throw std::runtime_error("worker falhou ao carregar " + instancia_ + ": " + r.value("erro", ""));
}

void ProcessoWorker::encerrar() {
  if (pid_ > 0) {
    const std::string sair = "{\"cmd\":\"sair\"}\n";
    [[maybe_unused]] auto n = write(fd_in_, sair.data(), sair.size());
    close(fd_in_);
    close(fd_out_);
    // Dá um tempo curto para sair sozinho; depois força.
    for (int i = 0; i < 50; ++i) {
      if (waitpid(pid_, nullptr, WNOHANG) == pid_) { pid_ = -1; return; }
      usleep(10000);
    }
    kill(pid_, SIGKILL);
    waitpid(pid_, nullptr, 0);
    pid_ = -1;
  }
}

bool ProcessoWorker::ler_linha(std::string& linha, double timeout_s) {
  const auto fim = std::chrono::steady_clock::now() + std::chrono::duration<double>(timeout_s);
  while (true) {
    const auto pos = buffer_.find('\n');
    if (pos != std::string::npos) {
      linha = buffer_.substr(0, pos);
      buffer_.erase(0, pos + 1);
      return true;
    }
    const auto resta = std::chrono::duration_cast<std::chrono::milliseconds>(
        fim - std::chrono::steady_clock::now()).count();
    if (resta <= 0) return false;
    pollfd pfd{fd_out_, POLLIN, 0};
    const int r = poll(&pfd, 1, static_cast<int>(resta));
    if (r <= 0) return false;
    char tmp[65536];
    const ssize_t n = read(fd_out_, tmp, sizeof tmp);
    if (n <= 0) return false;
    buffer_.append(tmp, static_cast<size_t>(n));
  }
}

json ProcessoWorker::pedir(const json& pedido, double timeout_s) {
  const std::string s = pedido.dump() + "\n";
  size_t enviado = 0;
  while (enviado < s.size()) {
    const ssize_t n = write(fd_in_, s.data() + enviado, s.size() - enviado);
    if (n <= 0) break;
    enviado += static_cast<size_t>(n);
  }
  std::string linha;
  if (enviado == s.size() && ler_linha(linha, timeout_s)) {
    try {
      return json::parse(linha);
    } catch (const std::exception& e) {
      // resposta corrompida: cai no reinício abaixo
    }
  }
  // Falha: reinicia o processo para os próximos pedidos.
  kill(pid_, SIGKILL);
  waitpid(pid_, nullptr, 0);
  close(fd_in_);
  close(fd_out_);
  pid_ = -1;
  iniciar();
  return json{{"ok", false}, {"erro", "timeout ou falha do processo"}};
}

Simulador::Simulador(const std::string& instancia, int n_processos, double timeout_s)
    : instancia_(instancia), timeout_s_(timeout_s) {
  if (n_processos < 1) n_processos = 1;
  // Os processos são criados em paralelo (carregar o clima leva ~1 s cada).
  procs_.resize(static_cast<size_t>(n_processos));
  std::vector<std::thread> criar;
  std::string erro;
  std::mutex m_erro;
  for (int i = 0; i < n_processos; ++i) {
    criar.emplace_back([&, i] {
      try {
        const std::string log = raiz_projeto() + "/resultados/logs/worker_" + instancia +
                                "_" + std::to_string(i) + ".log";
        procs_[static_cast<size_t>(i)] = std::make_unique<ProcessoWorker>(instancia, log);
      } catch (const std::exception& e) {
        std::lock_guard<std::mutex> g(m_erro);
        erro = e.what();
      }
    });
  }
  for (auto& t : criar) t.join();
  if (!erro.empty()) throw std::runtime_error(erro);
  for (int i = 0; i < n_processos; ++i) threads_.emplace_back(&Simulador::laco, this, i);
}

Simulador::~Simulador() {
  {
    std::lock_guard<std::mutex> g(mtx_);
    parar_ = true;
  }
  cv_.notify_all();
  for (auto& t : threads_) t.join();
}

void Simulador::laco(int i) {
  auto& proc = *procs_[static_cast<size_t>(i)];
  while (true) {
    Tarefa t;
    std::chrono::steady_clock::time_point inicio;
    {
      std::unique_lock<std::mutex> g(mtx_);
      cv_.wait(g, [&] { return parar_ || !fila_.empty(); });
      if (parar_ && fila_.empty()) return;
      t = std::move(fila_.front());
      fila_.pop_front();
      inicio = std::chrono::steady_clock::now();
      if (inicio_primeiro_ns_.load(std::memory_order_relaxed) == 0)
        inicio_primeiro_ns_.store(
            std::chrono::duration_cast<std::chrono::nanoseconds>(inicio.time_since_epoch()).count(),
            std::memory_order_relaxed);
    }
    json r;
    try {
      r = proc.pedir(t.pedido, timeout_s_);
    } catch (const std::exception& e) {
      r = json{{"ok", false}, {"erro", e.what()}};
    }
    const auto fim = std::chrono::steady_clock::now();
    tempo_ocupado_ns_.fetch_add(
        std::chrono::duration_cast<std::chrono::nanoseconds>(fim - inicio).count(),
        std::memory_order_relaxed);
    const auto fim_ns =
        std::chrono::duration_cast<std::chrono::nanoseconds>(fim.time_since_epoch()).count();
    auto ultimo_ns = fim_ultimo_ns_.load(std::memory_order_relaxed);
    while (ultimo_ns < fim_ns &&
           !fim_ultimo_ns_.compare_exchange_weak(ultimo_ns, fim_ns, std::memory_order_relaxed)) {}
    t.resposta.set_value(std::move(r));
  }
}

std::vector<json> Simulador::simular_lote(const std::vector<json>& pedidos) {
  std::vector<std::future<json>> futuros;
  {
    std::lock_guard<std::mutex> g(mtx_);
    for (const auto& p : pedidos) {
      Tarefa t;
      t.pedido = p;
      futuros.push_back(t.resposta.get_future());
      fila_.push_back(std::move(t));
    }
  }
  cv_.notify_all();
  std::vector<json> out;
  out.reserve(futuros.size());
  for (auto& f : futuros) out.push_back(f.get());
  return out;
}

json Simulador::simular(const json& pedido) { return simular_lote({pedido}).front(); }

json Simulador::descrever() { return simular(json{{"cmd", "descrever"}}); }

void Simulador::reiniciar_medicao() {
  tempo_ocupado_ns_.store(0, std::memory_order_relaxed);
  inicio_primeiro_ns_.store(0, std::memory_order_relaxed);
  fim_ultimo_ns_.store(0, std::memory_order_relaxed);
}

double Simulador::ocupacao_workers() const {
  const auto intervalo = fim_ultimo_ns_.load(std::memory_order_relaxed) -
                         inicio_primeiro_ns_.load(std::memory_order_relaxed);
  if (intervalo <= 0) return 0.0;
  return static_cast<double>(tempo_ocupado_ns_.load(std::memory_order_relaxed)) /
         (static_cast<double>(intervalo) * n_processos());
}

}  // namespace aletas
