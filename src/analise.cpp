#include "aletas/analise.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>

#include "aletas/experimento.hpp"
#include "aletas/simulador.hpp"

namespace aletas {

namespace fs = std::filesystem;

ResultadoWilcoxon wilcoxon_pareado(const std::vector<double>& d_in) {
  std::vector<double> d;
  for (double v : d_in)
    if (v != 0.0 && std::isfinite(v)) d.push_back(v);
  ResultadoWilcoxon r;
  r.n = static_cast<int>(d.size());
  if (r.n == 0) return r;
  // Postos de |d| com média nos empates.
  std::vector<size_t> idx(d.size());
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return std::fabs(d[a]) < std::fabs(d[b]); });
  std::vector<double> posto(d.size());
  for (size_t i = 0; i < idx.size();) {
    size_t j = i;
    while (j + 1 < idx.size() && std::fabs(d[idx[j + 1]]) == std::fabs(d[idx[i]])) ++j;
    const double medio = (static_cast<double>(i + 1) + static_cast<double>(j + 1)) / 2.0;
    for (size_t k = i; k <= j; ++k) posto[idx[k]] = medio;
    i = j + 1;
  }
  for (size_t i = 0; i < d.size(); ++i) (d[i] > 0 ? r.w_mais : r.w_menos) += posto[i];
  r.estatistica = std::min(r.w_mais, r.w_menos);
  // p exato: sob H0 cada sinal é ±1 com prob. 1/2; conta as 2^n somas W+ (n <= 25).
  if (r.n > 25) {  // aproximação normal (não usada nos nossos experimentos, n <= 10)
    const double n = r.n, mu = n * (n + 1) / 4, sd = std::sqrt(n * (n + 1) * (2 * n + 1) / 24);
    const double z = (r.estatistica - mu + 0.5) / sd;
    r.p = std::min(1.0, 2 * 0.5 * std::erfc(-z / std::sqrt(2.0)));
    return r;
  }
  const unsigned long total = 1ul << r.n;
  unsigned long extremos = 0;
  const double eps = 1e-9;
  for (unsigned long m = 0; m < total; ++m) {
    double w = 0;
    for (int i = 0; i < r.n; ++i)
      if (m >> i & 1ul) w += posto[static_cast<size_t>(i)];
    const double soma = r.w_mais + r.w_menos;
    if (std::min(w, soma - w) <= r.estatistica + eps) ++extremos;
  }
  r.p = std::min(1.0, static_cast<double>(extremos) / static_cast<double>(total));
  return r;
}

namespace {

struct Linha {
  std::string inst, rep, met;
  int semente = 0;
  double alvo = 0, f = 0, erro_pct = 0, violacao = 0, apogeu = 0, sm_min = 0, sm_max = 0;
  double sf = 0, massa = 0, area = 0, tempo = 0;
  int sims = 0, sims1 = -1;
  bool viavel = false;
  double valor_deb() const { return viavel ? f : 1e6 + violacao; }  // escalar coerente com Deb
};

std::vector<std::string> separar(const std::string& s, char c) {
  std::vector<std::string> v;
  std::stringstream ss(s);
  std::string t;
  while (std::getline(ss, t, c)) v.push_back(t);
  return v;
}

double num(const std::string& s) {
  try {
    return std::stod(s);
  } catch (...) {
    return std::numeric_limits<double>::quiet_NaN();
  }
}

std::vector<Linha> ler_resumo(const std::string& arq) {
  std::ifstream f(arq);
  if (!f) throw std::runtime_error("não encontrado: " + arq);
  std::string l;
  std::getline(f, l);
  std::vector<Linha> v;
  while (std::getline(f, l)) {
    const auto c = separar(l, ',');
    if (c.size() < 20) continue;
    Linha x;
    x.inst = c[0]; x.rep = c[1]; x.met = c[2]; x.semente = std::stoi(c[3]);
    x.alvo = num(c[4]); x.sims = std::stoi(c[6]); x.f = num(c[7]); x.erro_pct = num(c[8]);
    x.viavel = c[9] == "1"; x.violacao = num(c[10]); x.apogeu = num(c[11]);
    x.sm_min = num(c[13]); x.sm_max = num(c[14]); x.sf = num(c[15]); x.massa = num(c[16]);
    x.area = num(c[17]); x.sims1 = std::stoi(c[18]); x.tempo = num(c[19]);
    v.push_back(x);
  }
  return v;
}

double media(const std::vector<double>& v) {
  return v.empty() ? NAN : std::accumulate(v.begin(), v.end(), 0.0) / static_cast<double>(v.size());
}
double desvio(const std::vector<double>& v) {
  if (v.size() < 2) return NAN;
  const double m = media(v);
  double s = 0;
  for (double x : v) s += (x - m) * (x - m);
  return std::sqrt(s / static_cast<double>(v.size() - 1));
}
double mediana(std::vector<double> v) {
  if (v.empty()) return NAN;
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// Número formatado em português (vírgula decimal) para as tabelas LaTeX.
std::string br(double v, int casas) {
  if (!std::isfinite(v)) return "--";
  std::ostringstream s;
  s << std::fixed << std::setprecision(casas) << v;
  std::string t = s.str();
  std::replace(t.begin(), t.end(), '.', ',');
  return t;
}

const std::map<std::string, std::string> kNomeMetodo = {
    {"original", "Original"}, {"aleatoria", "Aleatória"}, {"de", "DE"},
    {"de_bl", "DE+BL"}, {"de_cobyqa", "DE+COBYQA"}, {"de_cobyqa_bl", "DE+COBYQA+BL"},
    {"de_bl_cobyqa", "DE+BL+COBYQA"}};
const std::map<std::string, std::string> kNomeInst = {
    {"genesis", "GENESIS"}, {"prometheus", "Prometheus"}, {"lince", "Lince"}};
std::string nome_inst(const std::string& s) { return kNomeInst.count(s) ? kNomeInst.at(s) : s; }
std::string nome_met(const std::string& s) { return kNomeMetodo.count(s) ? kNomeMetodo.at(s) : s; }
std::string nome_rep(const std::string& s) { return s == "livre" ? "Livre" : "Trapezoidal"; }

}  // namespace

void analisar(const ConfigExperimento& cfg) {
  const auto linhas = ler_resumo(cfg.dir_saida() + "/resumo.csv");
  const std::string dir_a = raiz_projeto() + "/resultados/analise/" + cfg.nome;
  const std::string dir_t = raiz_projeto() + "/relatorio/dados/" + cfg.nome;
  fs::create_directories(dir_a);
  fs::create_directories(dir_t);

  // ------------------------------------------------ estatísticas por grupo
  std::map<std::tuple<std::string, std::string, std::string>, std::vector<Linha>> grupos;
  for (const auto& l : linhas) grupos[{l.inst, l.rep, l.met}].push_back(l);
  std::ofstream est(dir_a + "/estatisticas.csv");
  est << "instancia,representacao,metodo,execucoes,viaveis,taxa_viavel_pct,erro_media_m,erro_dp_m,"
         "erro_mediana_m,erro_melhor_m,erro_pior_m,erro_media_pct,atingiu_1pct,sims_ate_1pct_media,"
         "massa_aletas_media_kg,tempo_medio_s\n";
  std::ofstream tex(dir_t + "/tab_resumo.tex");
  tex << "% Gerado por: aletas analisar --config experimentos/" << cfg.nome << ".json\n";
  std::string inst_ant, rep_ant;
  bool primeiro_grupo = true;  // \midrule só entre grupos (o \bottomrule fica no .tex)
  for (const auto& inst : cfg.instancias)
    for (const auto& rep : cfg.representacoes) {
      if (!primeiro_grupo) tex << "\\midrule\n";
      primeiro_grupo = false;
      for (const auto& met : cfg.metodos) {
        const auto it = grupos.find({inst, rep, met});
        if (it == grupos.end()) continue;
        const auto& g = it->second;
        std::vector<double> fv, pct, s1, massa, tempo;
        for (const auto& l : g) {
          tempo.push_back(l.tempo);
          if (l.viavel) { fv.push_back(l.f); pct.push_back(l.erro_pct); massa.push_back(l.massa); }
          if (l.sims1 >= 0) s1.push_back(l.sims1);
        }
        const double taxa = 100.0 * static_cast<double>(fv.size()) / static_cast<double>(g.size());
        const double melhor = fv.empty() ? NAN : *std::min_element(fv.begin(), fv.end());
        const double pior = fv.empty() ? NAN : *std::max_element(fv.begin(), fv.end());
        est << std::setprecision(8) << inst << "," << rep << "," << met << "," << g.size() << ","
            << fv.size() << "," << taxa << "," << media(fv) << "," << desvio(fv) << "," << mediana(fv)
            << "," << melhor << "," << pior << "," << media(pct) << "," << s1.size() << ","
            << media(s1) << "," << media(massa) << "," << media(tempo) << "\n";
        tex << (inst != inst_ant ? nome_inst(inst) : "") << " & " << (rep != rep_ant ? nome_rep(rep) : "")
            << " & " << nome_met(met) << " & " << fv.size() << "/" << g.size() << " & "
            << br(media(fv), 1) << (fv.size() > 1 ? " $\\pm$ " + br(desvio(fv), 1) : "") << " & "
            << br(melhor, 1) << " & " << br(pior, 1) << " & " << s1.size() << " & "
            << br(media(s1), 0) << " \\\\\n";
        inst_ant = inst;
        rep_ant = rep;
      }
      rep_ant.clear();
    }

  // ------------------------------------------------ Wilcoxon pareado por semente
  // Cada pergunta (par de métodos, ou livre x trapezoidal) é testada em vários casos
  // (instância x representação). O p-valor é ajustado por Holm dentro de cada pergunta, para
  // controlar o erro de família; a coluna "Vence" usa o p ajustado.
  const std::vector<std::pair<std::string, std::string>> comparacoes = {
      {"de", "aleatoria"}, {"de_bl", "de"}, {"de_cobyqa", "de"}, {"de_cobyqa", "de_bl"},
      {"de_cobyqa_bl", "de"}, {"de_cobyqa_bl", "de_bl"}, {"de_cobyqa_bl", "de_cobyqa"},
      {"de_bl_cobyqa", "de"}, {"de_bl_cobyqa", "de_bl"}, {"de_bl_cobyqa", "de_cobyqa"},
      {"de_bl_cobyqa", "de_cobyqa_bl"}};
  struct LinhaW {
    std::string inst, ra, ma, rb, mb, rotulo, familia;
    size_t pares = 0;
    ResultadoWilcoxon w;
    double md = 0, p_holm = 1;
  };
  std::vector<LinhaW> lw;
  auto por_semente = [&](const std::string& i, const std::string& r, const std::string& m) {
    std::map<int, double> v;
    const auto it = grupos.find({i, r, m});
    if (it != grupos.end())
      for (const auto& l : it->second) v[l.semente] = l.valor_deb();
    return v;
  };
  auto comparar = [&](const std::string& i, const std::string& ra, const std::string& ma,
                      const std::string& rb, const std::string& mb, const std::string& rotulo) {
    const auto a = por_semente(i, ra, ma), b = por_semente(i, rb, mb);
    std::vector<double> d;
    for (const auto& [s, va] : a)
      if (b.count(s)) d.push_back(va - b.at(s));
    if (d.empty()) return;
    LinhaW l{i, ra, ma, rb, mb, rotulo, ma + "|" + mb + "|" + (ra == rb ? "mesma" : "livre_trap"), d.size(),
             wilcoxon_pareado(d), mediana(d), 1};
    lw.push_back(l);
  };
  for (const auto& inst : cfg.instancias) {
    for (const auto& rep : cfg.representacoes)
      for (const auto& [ma, mb] : comparacoes) comparar(inst, rep, ma, rep, mb, nome_rep(rep));
    for (const std::string m : {"de_bl", "de_cobyqa", "de_cobyqa_bl", "de_bl_cobyqa"})
      comparar(inst, "livre", m, "trapezoidal", m, "Livre $\\times$ Trap.");
  }
  {  // Holm por família: p_(k) ajustado = max_{j<=k} min(1, (m - j + 1) p_(j))
    std::map<std::string, std::vector<size_t>> fam;
    for (size_t k = 0; k < lw.size(); ++k) fam[lw[k].familia].push_back(k);
    for (auto& [nome, idx] : fam) {
      std::sort(idx.begin(), idx.end(), [&](size_t x, size_t y) { return lw[x].w.p < lw[y].w.p; });
      double acum = 0;
      for (size_t r = 0; r < idx.size(); ++r) {
        acum = std::max(acum, std::min(1.0, static_cast<double>(idx.size() - r) * lw[idx[r]].w.p));
        lw[idx[r]].p_holm = acum;
      }
    }
  }
  std::ofstream wcsv(dir_a + "/wilcoxon.csv");
  wcsv << "instancia,representacao,metodo_a,metodo_b,pares,n_nao_nulos,w_mais,w_menos,estatistica,"
          "p_valor,p_holm,mediana_diferenca,conclusao\n";
  std::ofstream wtex(dir_t + "/tab_wilcoxon.tex");
  wtex << "% Gerado por: aletas analisar. Diferença = A - B no valor de Deb (f se viável; 1e6 + V se inviável).\n";
  std::string inst_w;
  for (const auto& l : lw) {
    std::string conc = "sem diferença";
    if (l.p_holm < 0.05)
      conc = l.md < 0 || (l.md == 0 && l.w.w_menos > l.w.w_mais) ? "A melhor" : "B melhor";
    wcsv << std::setprecision(8) << l.inst << "," << l.rotulo << "," << l.ma << "," << l.mb << "," << l.pares
         << "," << l.w.n << "," << l.w.w_mais << "," << l.w.w_menos << "," << l.w.estatistica << "," << l.w.p
         << "," << l.p_holm << "," << l.md << "," << conc << "\n";
    if (!inst_w.empty() && l.inst != inst_w) wtex << "\\midrule\n";
    inst_w = l.inst;
    wtex << nome_inst(l.inst) << " & " << l.rotulo << " & " << nome_met(l.ma)
         << (l.ra != l.rb ? " (" + nome_rep(l.ra) + ")" : "") << " $\\times$ " << nome_met(l.mb)
         << (l.ra != l.rb ? " (" + nome_rep(l.rb) + ")" : "") << " & " << l.w.n << " & "
         << br(l.w.estatistica, 1) << " & " << br(l.w.p, 4) << " & " << br(l.p_holm, 4) << " & "
         << (conc == "A melhor" ? "A" : conc == "B melhor" ? "B" : "--") << " \\\\\n";
  }

  // ------------------------------------------------ curvas medianas de convergência
  const int passo = std::max(1, cfg.orcamento / 40);
  for (const auto& inst : cfg.instancias)
    for (const auto& rep : cfg.representacoes) {
      std::ofstream cv(dir_t + "/conv_" + inst + "_" + rep + ".csv");
      cv << "sims";
      std::vector<std::string> mets;
      for (const auto& m : cfg.metodos)
        if (m != "original") { mets.push_back(m); cv << "," << m; }
      cv << "\n";
      // por método: para cada semente, série (sims, melhor_f se viável)
      std::map<std::string, std::vector<std::vector<std::pair<int, double>>>> series;
      for (const auto& m : mets)
        for (int s : cfg.sementes) {
          std::ifstream f(cfg.dir_saida() + "/convergencia/" + inst + "_" + rep + "_" + m + "_" +
                          std::to_string(s) + ".csv");
          if (!f) continue;
          std::string l;
          std::getline(f, l);
          std::vector<std::pair<int, double>> ser;
          while (std::getline(f, l)) {
            const auto c = separar(l, ',');
            if (c.size() < 4) continue;
            ser.push_back({std::stoi(c[0]), c[3] == "1" ? num(c[1]) : std::numeric_limits<double>::infinity()});
          }
          series[m].push_back(ser);
        }
      for (int g = passo; g <= cfg.orcamento; g += passo) {
        cv << g;
        for (const auto& m : mets) {
          std::vector<double> vals;
          for (const auto& ser : series[m]) {
            double v = std::numeric_limits<double>::infinity();
            for (const auto& [n, f] : ser)
              if (n <= g) v = f;
            vals.push_back(v);
          }
          const double md = mediana(vals);
          cv << "," << (std::isfinite(md) ? std::to_string(md) : "nan");
        }
        cv << "\n";
      }
    }

  // ------------------------------------------------ aleta original × melhor otimizada (validação)
  std::ifstream fv(raiz_projeto() + "/resultados/aletas/validacao.csv");
  if (fv) {
    std::ofstream vt(dir_t + "/tab_validacao.tex");
    vt << "% Gerado por: aletas analisar (a partir de resultados/aletas/validacao.csv)\n";
    std::string l;
    std::getline(fv, l);
    while (std::getline(fv, l)) {
      const auto c = separar(l, ',');
      if (c.size() < 16) continue;
      vt << nome_inst(c[0]) << " & " << nome_rep(c[1]) << " & " << (c[2] == "original" ? "Original" : "Otimizada")
         << " & " << br(num(c[3]), 1) << " & " << br(num(c[4]), 1) << " & " << br(num(c[7]), 2) << " & "
         << br(num(c[9]), 2) << " & " << br(num(c[10]), 2) << " & " << br(num(c[12]), 3) << " & "
         << (c[6] == "1" ? "sim" : "não") << " \\\\\n";
    }
  }
  std::cout << "análise gravada em " << dir_a << " e " << dir_t << std::endl;
}

}  // namespace aletas
