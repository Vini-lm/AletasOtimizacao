#include "aletas/modelo.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace aletas {

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kSom0 = 340.29;  // m/s, ISA ao nível do mar
constexpr double kNu0 = 1.46e-5;  // m²/s, viscosidade cinemática ISA ao nível do mar
constexpr double kInvalida = 1e3;  // violação base de geometria não simulada

// Remove vértices consecutivos repetidos (ex.: trapézio com corda da ponta nula).
Poligono sem_repetidos(const Poligono& p) {
  Poligono q;
  for (const auto& v : p)
    if (q.empty() || std::hypot(v.x - q.back().x, v.y - q.back().y) > 1e-12) q.push_back(v);
  while (q.size() > 1 && std::hypot(q.front().x - q.back().x, q.front().y - q.back().y) <= 1e-12)
    q.pop_back();
  return q;
}
}  // namespace

Representacao representacao_de(const std::string& s) {
  if (s == "trapezoidal") return Representacao::Trapezoidal;
  if (s == "livre") return Representacao::Livre;
  throw std::invalid_argument("representação desconhecida: " + s);
}

std::string nome(Representacao r) {
  return r == Representacao::Trapezoidal ? "trapezoidal" : "livre";
}

Instancia Instancia::de_json(const std::string& nome_inst, const json& d) {
  Instancia in;
  in.nome = nome_inst;
  const json& b = d.at("base");
  const json& a = b.at("aletas");
  const json& m = d.at("meta");
  in.n_aletas = a.at("n").get<int>();
  in.raio = d.at("raio").get<double>();
  in.massa = b.at("massa").get<double>();
  in.cg = b.at("cg_sem_motor").get<double>();
  in.i11 = b.at("inercia").at(0).get<double>();
  in.i33 = b.at("inercia").at(2).get<double>();
  in.sinal = d.at("orientacao").get<std::string>() == "tail_to_nose" ? 1.0 : -1.0;
  in.posicao0 = a.at("position").get<double>();
  in.cr0 = a.at("root_chord").get<double>();
  in.ct0 = a.at("tip_chord").get<double>();
  in.s0 = a.at("span").get<double>();
  // Padrão do RocketPy quando o exemplo não informa: sweep_length = C_r - C_t.
  in.xr0 = a.contains("sweep_length") && !a["sweep_length"].is_null()
               ? a["sweep_length"].get<double>()
               : in.cr0 - in.ct0;
  in.cant = a.value("cant_angle", 0.0);
  in.t0 = m.at("espessura_original_m").get<double>();
  in.z_cauda = m.at("z_cauda_m").get<double>();
  in.z_coifa_base = m.at("z_coifa_base_m").get<double>();
  in.G = m.at("material").at("G_Pa").get<double>();
  in.rho = m.at("material").at("rho_kg_m3").get<double>();
  in.grade_mach = d.at("grade_mach").get<std::vector<double>>();
  for (const auto& alvo : m.at("alvos"))
    in.alvos.emplace_back(alvo.at("nome").get<std::string>(), alvo.at("h_m").get<double>());
  in.meta = m;
  return in;
}

Poligono Instancia::poligono_original() const {
  return {{0, 0}, {xr0, s0}, {xr0 + ct0, s0}, {cr0, 0}};
}

// ---------------------------------------------------------------- massa e inércia
MassaAletas massa_aletas(const Poligono& p, double t, double posicao, const Instancia& in) {
  const Momentos mo = momentos(p);
  const double R = in.raio;
  const double rt = in.rho * t;
  const double n = in.n_aletas;
  // ∫∫ (R + y)² dA = R² A + 2 R cy A + ∫∫ y² dA
  const double ir = R * R * mo.area + 2 * R * mo.cy * mo.area + mo.iy2;
  MassaAletas r;
  r.m = n * rt * mo.area;
  r.z = posicao - in.sinal * mo.cx;  // CG axial do conjunto, em coordenadas do foguete
  // Eixo transversal pelo CG: parcela axial (x - cx)² e parcela radial (r sen φ)²,
  // com Σ sen² φ_k = n/2 para n >= 3 aletas igualmente espaçadas.
  r.i11_proprio = n * rt * mo.ixx + (n / 2.0) * rt * ir;
  r.i33 = n * rt * ir;
  return r;
}

AjusteMassa ajustar_massa(const Poligono& p, double t, double posicao, const Instancia& in) {
  // Hipótese: a massa do exemplo inclui as aletas originais (espessura t0, material da instância).
  const MassaAletas o = massa_aletas(in.poligono_original(), in.t0, in.posicao0, in);
  const MassaAletas c = massa_aletas(p, t, posicao, in);
  AjusteMassa r;
  r.massa = in.massa - o.m + c.m;
  r.cg = (in.massa * in.cg - o.m * o.z + c.m * c.z) / r.massa;
  r.i11 = in.i11 + in.massa * std::pow(in.cg - r.cg, 2) -
          (o.i11_proprio + o.m * std::pow(o.z - r.cg, 2)) +
          (c.i11_proprio + c.m * std::pow(c.z - r.cg, 2));
  r.i33 = std::max(1e-9, in.i33 - o.i33 + c.i33);
  return r;
}

// ---------------------------------------------------------------- arrasto
double cf_placa(double reynolds, double mach) {
  // Placa plana turbulenta (Schlichting, como no OpenRocket); limite para Re baixo.
  double cf = reynolds < 1e4 ? 1.48e-2 : 1.0 / std::pow(1.50 * std::log(reynolds) - 5.6, 2);
  if (mach < 1.0)
    cf *= 1.0 - 0.1 * mach * mach;
  else
    cf /= std::pow(1.0 + 0.15 * mach * mach, 0.58);
  return cf;
}

double cd_bordo_ataque(double mach) {
  // Bordo de ataque arredondado, perpendicular ao escoamento (OpenRocket, Niskanen 2009).
  if (mach < 0.9) return std::pow(1.0 - mach * mach, -0.417) - 1.0;
  if (mach < 1.0) return 1.0 - 1.785 * (mach - 0.9);
  return 1.214 - 0.502 / (mach * mach) + 0.1095 / std::pow(mach, 4);
}

double cd_base(double mach) {
  // Arrasto de base (bordo de fuga quadrado).
  if (mach < 1.0) return 0.12 + 0.13 * mach * mach;
  return 0.25 / mach;
}

double cd_aletas(const Poligono& p, double t, double mach, const Instancia& in) {
  const double aref = kPi * in.raio * in.raio;
  const Momentos mo = momentos(p);
  const double s = envergadura(p);
  const double cmac = corda_media_aerodinamica(p);
  const double n = in.n_aletas;
  const double re = mach * kSom0 * cmac / kNu0;
  const double atrito = cf_placa(re, mach) * (1.0 + 2.0 * t / cmac) * (2.0 * n * mo.area) / aref;
  const double frontal = n * t * s / aref;
  const double gl = enflechamento_bordo_ataque(p);
  const double le = cd_bordo_ataque(mach) * std::pow(std::cos(gl), 2) * frontal;
  const double base = cd_base(mach) * frontal;
  return atrito + le + base;
}

std::vector<double> delta_cd(const Poligono& p, double t, const Instancia& in) {
  const Poligono o = in.poligono_original();
  std::vector<double> d;
  d.reserve(in.grade_mach.size());
  for (double m : in.grade_mach) d.push_back(cd_aletas(p, t, m, in) - cd_aletas(o, in.t0, m, in));
  return d;
}

// ---------------------------------------------------------------- flutter
double mach_flutter(const Poligono& p, double t, double G, double pressao) {
  const double a = momentos(p).area;
  const double s = envergadura(p);
  const double cr = p.back().x;  // último vértice = (C_r, 0)
  const double ar = s * s / a;
  const double lam = std::max(0.0, 2.0 * a / (s * cr) - 1.0);  // trapézio equivalente
  return std::sqrt(2.0 * G * (ar + 2.0) * std::pow(t / cr, 3) /
                   (1.337 * std::pow(ar, 3) * (lam + 1.0) * pressao));
}

double flutter_sf_min(const Poligono& p, double t, double G, const json& resp) {
  const auto& s = resp.at("serie");
  const auto ts = s.at("t").get<std::vector<double>>();
  const auto mach = s.at("mach").get<std::vector<double>>();
  const auto pr = s.at("pressao").get<std::vector<double>>();
  const double t_tr = resp.at("t_trilho").get<double>();
  double sf = std::numeric_limits<double>::infinity();
  for (size_t i = 0; i < ts.size(); ++i)
    if (ts[i] >= t_tr && mach[i] > 1e-6) sf = std::min(sf, mach_flutter(p, t, G, pr[i]) / mach[i]);
  return sf;
}

bool deb_melhor(const Avaliacao& a, const Avaliacao& b) {
  const bool va = a.viavel(), vb = b.viavel();
  if (va && vb) return a.f < b.f;
  if (va != vb) return va;
  return a.violacao < b.violacao;
}

// ---------------------------------------------------------------- problema
Problema::Problema(Instancia in, Representacao rep, double alvo, Config cfg)
    : in_(std::move(in)), rep_(rep), alvo_(alvo), cfg_(cfg) {
  const double cr0 = in_.cr0, s0 = in_.s0, t0 = in_.t0;
  if (rep_ == Representacao::Livre) {
    if (cfg_.largura_minima_livre <= 0 || cfg_.comprimento_minimo_aresta_livre <= 0 ||
        cfg_.angulo_minimo_livre_graus <= 0 || cfg_.angulo_minimo_livre_graus >= 180)
      throw std::invalid_argument("restrições geométricas livres inválidas");
    if (std::max(cfg_.fator_min * s0, cfg_.largura_minima_livre) * 1.0001 >
        cfg_.fator_max * s0 * 0.9999)
      throw std::invalid_argument("largura mínima livre incompatível com a envergadura máxima");
  }
  const double tmin = std::max(cfg_.espessura_minima, cfg_.fator_min * t0);
  const double tau_lo = tmin / (cfg_.fator_max * cr0), tau_hi = cfg_.fator_max * t0 / (cfg_.fator_min * cr0);
  if (rep_ == Representacao::Trapezoidal) {
    // x_T = [C_r, λ, S, β, X_B, τ]
    lo_ = {cfg_.fator_min * cr0, 0.0, cfg_.fator_min * s0, 0.0, -0.5 * cr0, tau_lo};
    hi_ = {cfg_.fator_max * cr0, 1.0, cfg_.fator_max * s0, 1.5, 0.5 * cr0, tau_hi};
  } else {
    // x = [C_r, X_B, τ, u_1, v_1, ..., u_k, v_k]
    lo_ = {cfg_.fator_min * cr0, -0.5 * cr0, tau_lo};
    hi_ = {cfg_.fator_max * cr0, 0.5 * cr0, tau_hi};
    const double vmax = cfg_.fator_max * s0 / (cfg_.fator_min * cr0);
    const double vmin = std::max(0.01, cfg_.largura_minima_livre / (cfg_.fator_max * cr0));
    for (int i = 0; i < cfg_.vertices_livres; ++i) {
      lo_.push_back(0.0);
      hi_.push_back(1.5);
      lo_.push_back(vmin);
      hi_.push_back(vmax);
    }
  }
}

int Problema::dimensao() const { return static_cast<int>(lo_.size()); }

std::vector<std::string> Problema::nomes_variaveis() const {
  if (rep_ == Representacao::Trapezoidal) return {"C_r", "lambda", "S", "beta", "X_B", "tau"};
  std::vector<std::string> v = {"C_r", "X_B", "tau"};
  for (int i = 1; i <= cfg_.vertices_livres; ++i) {
    v.push_back("u" + std::to_string(i));
    v.push_back("v" + std::to_string(i));
  }
  return v;
}

Vetor Problema::x_original() const {
  const double cr = in_.cr0, ct = in_.ct0, s = in_.s0, xr = in_.xr0;
  if (rep_ == Representacao::Trapezoidal) {
    const double beta = cr - ct > 1e-12 ? xr / (cr - ct) : 0.0;
    return {cr, ct / cr, s, beta, 0.0, in_.t0 / cr};
  }
  // Os 4 vértices livres descrevem o mesmo trapézio: meio do bordo de ataque, as duas
  // pontas e meio do bordo de fuga (pontos colineares não mudam a forma).
  Vetor x = {cr, 0.0, in_.t0 / cr};
  const Poligono pts = {{xr / 2, s / 2}, {xr, s}, {xr + ct, s}, {(xr + ct + cr) / 2, s / 2}};
  for (int i = 0; i < cfg_.vertices_livres; ++i) {
    const Ponto& p = pts[static_cast<size_t>(std::min(i, 3))];
    x.push_back(p.x / cr);
    x.push_back(p.y / cr);
  }
  return x;
}

Poligono Problema::vertices(const Vetor& x) const {
  if (rep_ == Representacao::Trapezoidal) {
    const double cr = x[0], ct = x[1] * cr, s = x[2], xr = x[3] * (cr - ct);
    return sem_repetidos({{0, 0}, {xr, s}, {xr + ct, s}, {cr, 0}});
  }
  const double cr = x[0];
  Poligono p = {{0, 0}};
  for (int i = 0; i < cfg_.vertices_livres; ++i)
    p.push_back({cr * x[static_cast<size_t>(3 + 2 * i)], cr * x[static_cast<size_t>(4 + 2 * i)]});
  p.push_back({cr, 0});
  return sem_repetidos(p);
}

double Problema::espessura(const Vetor& x) const {
  return rep_ == Representacao::Trapezoidal ? x[5] * x[0] : x[2] * x[0];
}

double Problema::posicao(const Vetor& x) const {
  const double xb = rep_ == Representacao::Trapezoidal ? x[4] : x[1];
  return in_.posicao0 - in_.sinal * xb;  // X_B > 0 desloca para a cauda
}

Vetor Problema::g_geo(const Vetor& x) const {
  const Poligono p = vertices(x);
  const Momentos mo = momentos(p);
  const double cr = x[0], s = envergadura(p), t = espessura(x), pos = posicao(x);
  const double cr0 = in_.cr0, s0 = in_.s0, t0 = in_.t0;
  const double tmin = std::max(cfg_.espessura_minima, cfg_.fator_min * t0);
  double xmax = 0;
  for (const auto& v : p) xmax = std::max(xmax, v.x);
  Vetor g = {
      static_cast<double>(n_autointersecoes(p)),               // sem autointerseção
      mo.area_assinada >= -1e-12 ? 1.0 : 0.0,                    // orientação/área válidas
      (cfg_.fator_min * cr0 - cr) / cr0, (cr - cfg_.fator_max * cr0) / cr0,
      (cfg_.fator_min * s0 - s) / s0, (s - cfg_.fator_max * s0) / s0,
      (tmin - t) / t0, (t - cfg_.fator_max * t0) / t0,
      in_.sinal * (in_.z_cauda - (pos - in_.sinal * cr)) / cr0,  // raiz não passa da cauda
      in_.sinal * (pos - in_.z_coifa_base) / cr0,                // nem entra na coifa
      (xmax - 1.5 * cr) / cr0,                                   // u <= 1,5
  };
  if (rep_ == Representacao::Livre) {
    // Usa os pontos sem remover repetições para manter o número de restrições fixo.
    // A restrição de aresta mínima rejeita pontos repetidos ou quase coincidentes.
    Poligono bruto = {{0, 0}};
    double y_min = std::numeric_limits<double>::infinity();
    for (int i = 0; i < cfg_.vertices_livres; ++i) {
      const double px = cr * x[static_cast<size_t>(3 + 2 * i)];
      const double py = cr * x[static_cast<size_t>(4 + 2 * i)];
      bruto.push_back({px, py});
      y_min = std::min(y_min, py);
    }
    bruto.push_back({cr, 0});

    g.push_back((cfg_.largura_minima_livre - y_min) / cfg_.largura_minima_livre);
    const double cos_min = std::cos(cfg_.angulo_minimo_livre_graus * kPi / 180.0);
    const size_t n = bruto.size();
    for (size_t i = 0; i < n; ++i) {
      const Ponto& a = bruto[(i + n - 1) % n];
      const Ponto& b = bruto[i];
      const Ponto& c = bruto[(i + 1) % n];
      const double e1x = b.x - a.x, e1y = b.y - a.y;
      const double e2x = c.x - b.x, e2y = c.y - b.y;
      const double cruz = e1x * e2y - e1y * e2x;
      const double aresta = std::hypot(e2x, e2y);

      // Percurso horário: cruz <= 0 em todo vértice para manter o polígono convexo.
      g.push_back(cruz / (cr0 * cr0));

      // O ângulo é calculado entre os raios do vértice para seus vizinhos.
      const double r1x = a.x - b.x, r1y = a.y - b.y;
      const double r2x = c.x - b.x, r2y = c.y - b.y;
      const double norma = std::hypot(r1x, r1y) * std::hypot(r2x, r2y);
      const double cos_angulo = norma > 1e-15 ? (r1x * r2x + r1y * r2y) / norma : 1.0;
      g.push_back(cos_angulo - cos_min);

      g.push_back((cfg_.comprimento_minimo_aresta_livre - aresta) /
                  cfg_.comprimento_minimo_aresta_livre);
    }
  }
  return g;
}

int Problema::fora_dos_limites(const Vetor& x, double tol) const {
  for (size_t i = 0; i < x.size() && i < lo_.size(); ++i) {
    const double folga = tol * std::max(1.0, hi_[i] - lo_[i]);
    if (x[i] < lo_[i] - folga || x[i] > hi_[i] + folga) return static_cast<int>(i);
  }
  return -1;
}

Vetor Problema::limitar(Vetor x) const {
  for (size_t i = 0; i < x.size(); ++i) x[i] = std::clamp(x[i], lo_[i], hi_[i]);
  return x;
}

Vetor Problema::reparar(Vetor x) const {
  x = limitar(x);
  const double cr = x[0];
  const double s0 = in_.s0, t0 = in_.t0, cr0 = in_.cr0;
  const bool trap = rep_ == Representacao::Trapezoidal;
  if (!trap) {
    // 1) Mantém uma largura mínima entre cada vértice livre e a raiz.
    const int k = cfg_.vertices_livres;
    const double y_min = cfg_.largura_minima_livre / cr;
    for (int i = 0; i < k; ++i)
      x[static_cast<size_t>(4 + 2 * i)] = std::max(x[static_cast<size_t>(4 + 2 * i)], y_min);

    auto ordenar_vertices = [&] {
      std::vector<std::pair<double, std::pair<double, double>>> pts;
      for (int i = 0; i < k; ++i) {
        const double u = x[static_cast<size_t>(3 + 2 * i)];
        const double v = x[static_cast<size_t>(4 + 2 * i)];
        pts.push_back({std::atan2(v, u - 0.5), {u, v}});
      }
      std::sort(pts.begin(), pts.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
      for (int i = 0; i < k; ++i) {
        x[static_cast<size_t>(3 + 2 * i)] = pts[static_cast<size_t>(i)].second.first;
        x[static_cast<size_t>(4 + 2 * i)] = pts[static_cast<size_t>(i)].second.second;
      }
    };
    ordenar_vertices();

    // 2) Envergadura dentro dos limites, escalando a partir da largura mínima para
    // preservar a folga à raiz quando a envergadura é reduzida.
    double vmax = 0;
    for (int i = 0; i < k; ++i) vmax = std::max(vmax, x[static_cast<size_t>(4 + 2 * i)]);
    const double s = cr * vmax;
    const double s_min = std::max(cfg_.fator_min * s0, cfg_.largura_minima_livre);
    const double alvo = std::clamp(s, s_min * 1.0001, cfg_.fator_max * s0 * 0.9999);
    if (s > cfg_.largura_minima_livre + 1e-15) {
      const double escala = (alvo - cfg_.largura_minima_livre) / (s - cfg_.largura_minima_livre);
      for (int i = 0; i < k; ++i) {
        const size_t iv = static_cast<size_t>(4 + 2 * i);
        const double y = cr * x[iv];
        x[iv] = (cfg_.largura_minima_livre + (y - cfg_.largura_minima_livre) * escala) / cr;
      }
    } else {
      for (int i = 0; i < k; ++i)
        x[static_cast<size_t>(4 + 2 * i)] = alvo / cr;
    }
    ordenar_vertices();
  }
  // 3) Espessura dentro de [max(2 mm, 0,5 t_0); 1,5 t_0].
  const size_t it = trap ? 5 : 2;
  const double tmin = std::max(cfg_.espessura_minima, cfg_.fator_min * t0);
  x[it] = std::clamp(x[it] * cr, tmin * 1.0001, cfg_.fator_max * t0 * 0.9999) / cr;
  // 4) Posição: a raiz fica entre a cauda e a base da coifa.
  const size_t ib = trap ? 4 : 1;
  const double s_ = in_.sinal, p0 = in_.posicao0;
  const double xb_min = std::max(lo_[ib], s_ * (p0 - in_.z_coifa_base));
  const double xb_max = std::min(hi_[ib], s_ * (p0 - in_.z_cauda) - cr);
  if (xb_min <= xb_max) x[ib] = std::clamp(x[ib], xb_min, xb_max);
  (void)cr0;
  return limitar(x);
}

json Problema::pedido(const Vetor& x, bool passo_fino) const {
  for (double g : g_geo(x))
    if (g > 1e-12) return json();  // geometria inválida: não simula
  const Poligono p = vertices(x);
  const double t = espessura(x), pos = posicao(x);
  json aleta;
  if (rep_ == Representacao::Trapezoidal) {
    const double cr = x[0], ct = x[1] * cr;
    aleta = {{"tipo", "trapezoidal"}, {"span", x[2]}, {"root_chord", cr}, {"tip_chord", ct},
             {"sweep_length", x[3] * (cr - ct)}, {"posicao", pos}};
  } else {
    json pts = json::array();
    for (const auto& v : p) pts.push_back({v.x, v.y});
    aleta = {{"tipo", "livre"}, {"pontos", pts}, {"posicao", pos}};
  }
  const AjusteMassa am = ajustar_massa(p, t, pos, in_);
  return json{{"cmd", "simular"},
              {"passo_fino", passo_fino},
              {"candidato",
               {{"aletas", aleta},
                {"massa", am.massa},
                {"cg_sem_motor", am.cg},
                {"inercia", {am.i11, am.i11, am.i33}},
                {"delta_cd", {{"mach", in_.grade_mach}, {"cd", delta_cd(p, t, in_)}}}}}};
}

Avaliacao Problema::avaliar_geometria_invalida(const Vetor& x) const {
  Avaliacao a;
  a.g = g_geo(x);
  double v = 0;
  for (double g : a.g) v += std::max(0.0, g);
  a.violacao = kInvalida + v;
  a.erro = "geometria inválida (não simulada)";
  return a;
}

Avaliacao Problema::avaliar_resposta(const Vetor& x, const json& resp) const {
  Avaliacao a;
  a.simulada = true;
  a.g = g_geo(x);
  const Poligono p = vertices(x);
  const double t = espessura(x);
  a.area = momentos(p).area;
  a.massa_aletas = massa_aletas(p, t, posicao(x), in_).m;
  if (!resp.value("ok", false)) {
    a.erro = resp.value("erro", "falha na simulação");
    a.violacao = 1e6;
    return a;
  }
  const double fs = 1.0 + cfg_.margem_flutter;
  if (resp.value("pre_triagem", false)) {
    // Instável na partida: não houve voo. Só as restrições de margem estática são conhecidas.
    a.sm_min = resp.at("sm_min").get<double>();
    a.sm_max = resp.at("sm_max").get<double>();
    a.sm_trilho = resp.at("sm_trilho").get<double>();
    a.apogeu = std::numeric_limits<double>::quiet_NaN();
    a.g.push_back((cfg_.sm_min - a.sm_min) / cfg_.sm_min);
    a.g.push_back((a.sm_max - cfg_.sm_max) / cfg_.sm_max);
    a.g.push_back(0.0);
    a.g.push_back(0.0);
    a.violacao = 0;
    for (double g : a.g) a.violacao += std::max(0.0, g);
    a.erro = "instável na partida (sem voo)";
    return a;
  }
  a.apogeu = resp.at("apogeu").get<double>();
  a.sm_min = resp.at("sm_min").get<double>();
  a.sm_max = resp.at("sm_max").get<double>();
  a.sm_trilho = resp.at("sm_trilho").get<double>();
  a.v_max = resp.at("v_max").get<double>();
  a.p_hz = resp.at("p_max_hz").get<double>();
  a.sf_flutter = flutter_sf_min(p, t, in_.G, resp);
  a.f = std::fabs(a.apogeu - alvo_);
  a.g.push_back((cfg_.sm_min - a.sm_min) / cfg_.sm_min);
  a.g.push_back((a.sm_max - cfg_.sm_max) / cfg_.sm_max);
  a.g.push_back((fs - a.sf_flutter) / fs);
  a.g.push_back((a.p_hz - cfg_.p_max_hz) / cfg_.p_max_hz);
  a.violacao = 0;
  for (double g : a.g) a.violacao += std::max(0.0, g);
  return a;
}

}  // namespace aletas
