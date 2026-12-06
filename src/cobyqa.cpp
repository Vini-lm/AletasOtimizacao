// Núcleo do COBYQA (Ragonneau, "Model-Based Derivative-Free Optimization Methods and Software",
// tese PolyU 2022, cap. 6; pacote Python `cobyqa`). Referências de seção abaixo seguem a tese:
//   5.1  modelos quadráticos por interpolação de norma de Frobenius mínima (atualização de Powell);
//   5.2  conjunto de interpolação, polinômios de Lagrange e substituição de pontos;
//   6.2  passos de Byrd-Omojokun (normal + tangencial) por gradiente conjugado truncado;
//   6.3  multiplicadores de Lagrange, função de mérito ℓ2 e parâmetro de penalidade;
//   6.4  razão de redução, raios Δ (região de confiança) e ρ (interpolação), passo de geometria.
// Tudo em coordenadas normalizadas u in [0,1]^n; sem dependências externas.
#include "aletas/cobyqa.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>

namespace aletas {
namespace {

using V = Vetor;
constexpr double kInf = std::numeric_limits<double>::infinity();

int tam(const V& v) { return static_cast<int>(v.size()); }
double dot(const V& a, const V& b) {
  double s = 0;
  for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}
double norma(const V& a) { return std::sqrt(dot(a, a)); }
// a + t b
V axpy(const V& a, double t, const V& b) {
  V r = a;
  for (size_t i = 0; i < a.size(); ++i) r[i] += t * b[i];
  return r;
}
V menos(const V& a, const V& b) { return axpy(a, -1.0, b); }

struct Mat {
  int n = 0, m = 0;  // linhas, colunas
  V a;
  Mat() = default;
  Mat(int n_, int m_) : n(n_), m(m_), a(static_cast<size_t>(n_) * static_cast<size_t>(m_), 0.0) {}
  double& operator()(int i, int j) { return a[static_cast<size_t>(i) * static_cast<size_t>(m) + static_cast<size_t>(j)]; }
  double operator()(int i, int j) const { return a[static_cast<size_t>(i) * static_cast<size_t>(m) + static_cast<size_t>(j)]; }
  double maxabs() const {
    double s = 0;
    for (double v : a) s = std::max(s, std::fabs(v));
    return s;
  }
};
V mv(const Mat& H, const V& x) {
  V r(static_cast<size_t>(H.n), 0.0);
  for (int i = 0; i < H.n; ++i)
    for (int j = 0; j < H.m; ++j) r[static_cast<size_t>(i)] += H(i, j) * x[static_cast<size_t>(j)];
  return r;
}

// Fatoração LU densa com pivotamento parcial.
struct LU {
  Mat a;
  std::vector<int> piv;
  bool ok = false;
  void fatora(Mat m) {
    a = std::move(m);
    const int n = a.n;
    piv.assign(static_cast<size_t>(n), 0);
    const double amax = std::max(a.maxabs(), 1e-300);
    ok = true;
    for (int k = 0; k < n; ++k) {
      int p = k;
      for (int i = k + 1; i < n; ++i)
        if (std::fabs(a(i, k)) > std::fabs(a(p, k))) p = i;
      piv[static_cast<size_t>(k)] = p;
      if (std::fabs(a(p, k)) <= 1e-13 * amax) {
        ok = false;
        return;
      }
      if (p != k)
        for (int j = 0; j < n; ++j) std::swap(a(k, j), a(p, j));
      for (int i = k + 1; i < n; ++i) {
        const double l = a(i, k) / a(k, k);
        a(i, k) = l;
        for (int j = k + 1; j < n; ++j) a(i, j) -= l * a(k, j);
      }
    }
  }
  V resolve(V b) const {
    const int n = a.n;
    for (int k = 0; k < n; ++k) std::swap(b[static_cast<size_t>(k)], b[static_cast<size_t>(piv[static_cast<size_t>(k)])]);
    for (int i = 1; i < n; ++i)
      for (int j = 0; j < i; ++j) b[static_cast<size_t>(i)] -= a(i, j) * b[static_cast<size_t>(j)];
    for (int i = n - 1; i >= 0; --i) {
      for (int j = i + 1; j < n; ++j) b[static_cast<size_t>(i)] -= a(i, j) * b[static_cast<size_t>(j)];
      b[static_cast<size_t>(i)] /= a(i, i);
    }
    return b;
  }
};

// Polinômio quadrático q(x) = c + g·(x-xb) + ½ (x-xb)ᵀ H (x-xb).
struct Quad {
  V xb, g;
  double c = 0;
  Mat H;
  Quad() = default;
  explicit Quad(int n) : xb(static_cast<size_t>(n), 0.0), g(static_cast<size_t>(n), 0.0), H(n, n) {}
  double val(const V& x) const {
    const V d = menos(x, xb);
    return c + dot(g, d) + 0.5 * dot(d, mv(H, d));
  }
  V grad(const V& x) const { return axpy(g, 1.0, mv(H, menos(x, xb))); }
  void recentra(const V& x) {
    const double c2 = val(x);
    g = grad(x);
    c = c2;
    xb = x;
  }
};

// Sistema KKT da interpolação de norma de Frobenius mínima (Seção 5.1; Powell 2004):
//   [ A  X ] [λ]   [r]        A_kl = ½ (s_k·s_l)²,  X = [1  s_k],  H = Σ λ_k s_k s_kᵀ
//   [ Xᵀ 0 ] [θ] = [0]
// Os s_k = (y_k - xopt)/escala são escalonados para manter o sistema bem condicionado quando
// os pontos ficam muito próximos. A matriz é simétrica: as colunas de W⁻¹ dão os polinômios
// de Lagrange (rhs = e_k) e W⁻¹ w(x) dá os valores ℓ_k(x) (rhs = linha KKT de x).
struct Interp {
  int n = 0, npt = 0;
  double escala = 1;
  V xo;
  std::vector<V> S;
  LU lu;
  bool ok = false;

  void monta(const std::vector<V>& Y, const V& xo_) {
    xo = xo_;
    n = tam(xo);
    npt = static_cast<int>(Y.size());
    escala = 0;
    for (const auto& y : Y) escala = std::max(escala, norma(menos(y, xo)));
    ok = false;
    if (escala < 1e-300) return;
    S.clear();
    for (const auto& y : Y) {
      V s = menos(y, xo);
      for (double& v : s) v /= escala;
      S.push_back(std::move(s));
    }
    const int N = npt + n + 1;
    Mat W(N, N);
    for (int k = 0; k < npt; ++k) {
      for (int l = 0; l < npt; ++l) {
        const double t = dot(S[static_cast<size_t>(k)], S[static_cast<size_t>(l)]);
        W(k, l) = 0.5 * t * t;
      }
      W(k, npt) = W(npt, k) = 1.0;
      for (int j = 0; j < n; ++j) W(k, npt + 1 + j) = W(npt + 1 + j, k) = S[static_cast<size_t>(k)][static_cast<size_t>(j)];
    }
    lu.fatora(std::move(W));
    ok = lu.ok;
  }
  V rhs_ponto(const V& x) const {
    V s = menos(x, xo);
    for (double& v : s) v /= escala;
    V w(static_cast<size_t>(npt + n + 1), 0.0);
    for (int k = 0; k < npt; ++k) {
      const double t = dot(S[static_cast<size_t>(k)], s);
      w[static_cast<size_t>(k)] = 0.5 * t * t;
    }
    w[static_cast<size_t>(npt)] = 1.0;
    for (int j = 0; j < n; ++j) w[static_cast<size_t>(j) + static_cast<size_t>(npt) + 1] = s[static_cast<size_t>(j)];
    return w;
  }
  // Converte a solução [λ; c; g_s] em polinômio nas coordenadas originais (base xo).
  Quad poli(const V& sol) const {
    Quad q(n);
    q.xb = xo;
    q.c = sol[static_cast<size_t>(npt)];
    for (int j = 0; j < n; ++j) q.g[static_cast<size_t>(j)] = sol[static_cast<size_t>(j) + static_cast<size_t>(npt) + 1] / escala;
    for (int k = 0; k < npt; ++k) {
      const double lam = sol[static_cast<size_t>(k)] / (escala * escala);
      const V& s = S[static_cast<size_t>(k)];
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) q.H(i, j) += lam * s[static_cast<size_t>(i)] * s[static_cast<size_t>(j)];
    }
    return q;
  }
};

// Restrição linear a·d <= b.
struct Restr {
  V a;
  double b;
};

// Projeta r no núcleo das restrições do conjunto de trabalho W; devolve z = r - Aᵀy.
bool projeta(const std::vector<Restr>& R, const std::vector<int>& W, const V& r, V& z, V& y) {
  const int k = static_cast<int>(W.size());
  z = r;
  y.clear();
  if (k == 0) return true;
  Mat G(k, k);
  V rhs(static_cast<size_t>(k));
  for (int i = 0; i < k; ++i) {
    const V& ai = R[static_cast<size_t>(W[static_cast<size_t>(i)])].a;
    rhs[static_cast<size_t>(i)] = dot(ai, r);
    for (int j = 0; j < k; ++j) G(i, j) = dot(ai, R[static_cast<size_t>(W[static_cast<size_t>(j)])].a);
  }
  LU lu;
  lu.fatora(std::move(G));
  if (!lu.ok) return false;
  y = lu.resolve(rhs);
  for (int i = 0; i < k; ++i) z = axpy(z, -y[static_cast<size_t>(i)], R[static_cast<size_t>(W[static_cast<size_t>(i)])].a);
  return true;
}

// Minimiza gᵀd + ½ dᵀHd sujeito a R·d <= b e ||d|| <= raio, partindo do ponto viável d.
// Gradiente conjugado truncado projetado (Seção 6.2; análogo ao TRSBOX de Powell): o CG corre
// no núcleo das restrições ativas (conjunto de trabalho); ao bater numa restrição ela entra no
// conjunto e o CG reinicia; ao bater na esfera, para (Steihaug); em estacionariedade
// restringida, remove-se a restrição de multiplicador mais negativo.
V qp_tcg(const V& g, const Mat& H, const std::vector<Restr>& R, double raio, V d) {
  const int n = tam(g);
  const int nr = static_cast<int>(R.size());
  std::vector<int> W;
  std::vector<char> emW(static_cast<size_t>(nr), 0);
  V p(static_cast<size_t>(n), 0.0);
  const double hmax = H.maxabs();
  bool reinicia = true;
  double nz2_ant = 1, r0 = -1;
  const int maxit = 30 * (n + nr) + 100;
  for (int it = 0; it < maxit; ++it) {
    const V r = axpy(g, 1.0, mv(H, d));
    V z, y;
    if (!projeta(R, W, r, z, y)) break;
    const double nz = norma(z);
    if (r0 < 0) r0 = norma(r);
    if (nz <= 1e-10 * r0) {
      int jmin = -1;
      double mmin = -1e-10 * r0;
      for (int i = 0; i < static_cast<int>(W.size()); ++i)
        if (-y[static_cast<size_t>(i)] < mmin) {  // multiplicador μ = -y
          mmin = -y[static_cast<size_t>(i)];
          jmin = i;
        }
      if (jmin < 0) break;
      emW[static_cast<size_t>(W[static_cast<size_t>(jmin)])] = 0;
      W.erase(W.begin() + jmin);
      reinicia = true;
      continue;
    }
    const double nz2 = nz * nz;
    if (reinicia) {
      for (int i = 0; i < n; ++i) p[static_cast<size_t>(i)] = -z[static_cast<size_t>(i)];
    } else {
      const double beta = nz2 / nz2_ant;
      for (int i = 0; i < n; ++i) p[static_cast<size_t>(i)] = -z[static_cast<size_t>(i)] + beta * p[static_cast<size_t>(i)];
    }
    nz2_ant = nz2;
    reinicia = false;
    V Hp = mv(H, p);
    double kappa = dot(p, Hp), slope = dot(r, p);
    if (slope >= 0) {  // perda de conjugação numérica: volta à descida projetada
      for (int i = 0; i < n; ++i) p[static_cast<size_t>(i)] = -z[static_cast<size_t>(i)];
      Hp = mv(H, p);
      kappa = dot(p, Hp);
      slope = dot(r, p);
    }
    const double pp = dot(p, p);
    double alfa = kInf;
    if (kappa > 1e-12 * hmax * pp && kappa > 0) alfa = -slope / kappa;
    double amax = kInf;
    int jb = -1;
    const double np_ = std::sqrt(pp);
    for (int j = 0; j < nr; ++j) {
      if (emW[static_cast<size_t>(j)]) continue;
      const V& aj = R[static_cast<size_t>(j)].a;
      const double ap = dot(aj, p);
      if (ap > 1e-12 * norma(aj) * np_) {
        const double t = std::max(0.0, R[static_cast<size_t>(j)].b - dot(aj, d)) / ap;
        if (t < amax) {
          amax = t;
          jb = j;
        }
      }
    }
    const double dp = dot(d, p), dd = dot(d, d);
    const double rad = std::max(0.0, dp * dp + pp * (raio * raio - dd));
    const double ab = std::max(0.0, (-dp + std::sqrt(rad)) / pp);
    const double passo = std::min({alfa, amax, ab});
    d = axpy(d, passo, p);
    if (alfa <= amax && alfa <= ab) continue;  // mínimo ao longo de p: segue o CG
    if (amax <= ab && jb >= 0) {
      V zj, yj;
      const V& aj = R[static_cast<size_t>(jb)].a;
      if (!projeta(R, W, aj, zj, yj) || norma(zj) <= 1e-6 * norma(aj)) break;  // dependente: para
      W.push_back(jb);
      emW[static_cast<size_t>(jb)] = 1;
      reinicia = true;
      continue;
    }
    break;  // esfera
  }
  return d;
}

std::vector<Restr> restricoes_caixa(const V& xopt) {
  const int n = tam(xopt);
  std::vector<Restr> R;
  for (int i = 0; i < n; ++i) {
    V e(static_cast<size_t>(n), 0.0);
    e[static_cast<size_t>(i)] = 1.0;
    R.push_back({e, 1.0 - xopt[static_cast<size_t>(i)]});  // u_i + d_i <= 1
    e[static_cast<size_t>(i)] = -1.0;
    R.push_back({e, xopt[static_cast<size_t>(i)]});  // u_i + d_i >= 0
  }
  return R;
}

double viol_norma(const V& c) {
  double s = 0;
  for (double v : c)
    if (v > 0) s += v * v;
  return std::sqrt(s);
}

// Passo normal (Seção 6.2): reduz ψ(d) = ½ ||(c + J d)_+||² dentro de `raio` e da caixa.
// ψ é convexa e linear por partes na ativação; resolve-se uma sequência de quadráticas com o
// conjunto S das restrições violadas, com busca linear no ψ verdadeiro.
V passo_normal(const V& c, const std::vector<V>& J, const V& xopt, double raio) {
  const int n = tam(xopt), m = tam(c);
  V d(static_cast<size_t>(n), 0.0);
  if (m == 0) return d;
  const auto R = restricoes_caixa(xopt);
  auto psi = [&](const V& dd) {
    double s = 0;
    for (int i = 0; i < m; ++i) {
      const double v = c[static_cast<size_t>(i)] + dot(J[static_cast<size_t>(i)], dd);
      if (v > 0) s += v * v;
    }
    return 0.5 * s;
  };
  for (int ext = 0; ext < 20; ++ext) {
    V g(static_cast<size_t>(n), 0.0);
    Mat H(n, n);
    bool algum = false;
    for (int i = 0; i < m; ++i) {
      const V& Ji = J[static_cast<size_t>(i)];
      if (c[static_cast<size_t>(i)] + dot(Ji, d) <= 0) continue;
      algum = true;
      g = axpy(g, c[static_cast<size_t>(i)], Ji);
      for (int a = 0; a < n; ++a)
        for (int b = 0; b < n; ++b) H(a, b) += Ji[static_cast<size_t>(a)] * Ji[static_cast<size_t>(b)];
    }
    if (!algum) break;
    const V dn = qp_tcg(g, H, R, raio, d);
    const double p0 = psi(d);
    bool melhorou = false;
    double t = 1.0;
    for (int ls = 0; ls < 30; ++ls, t *= 0.5) {
      const V cand = axpy(d, t, menos(dn, d));
      if (psi(cand) < p0 - 1e-14 * p0) {
        d = cand;
        melhorou = true;
        break;
      }
    }
    if (!melhorou) break;
  }
  return d;
}

// Passo tangencial (Seção 6.2): minimiza o modelo quadrático do Lagrangiano partindo de d_n,
// sem piorar a violação linearizada: c_i + J_i d <= max(0, c_i + J_i d_n) para todo i.
V passo_tangencial(const V& gf, const Mat& HL, const V& c, const std::vector<V>& J, const V& dn,
                   const V& xopt, double delta) {
  auto R = restricoes_caixa(xopt);
  for (size_t i = 0; i < J.size(); ++i) {
    const double b = std::max(-c[i], dot(J[i], dn));
    if (b > norma(J[i]) * delta * 1.001 + 1e-12) continue;  // inativa dentro da região
    R.push_back({J[i], b});
  }
  return qp_tcg(gf, HL, R, delta, dn);
}

// Multiplicadores (Seção 6.3): mínimos quadrados não negativos min ||∇f + Σ λ_j a_j||², com as
// restrições potencialmente ativas na região de confiança (e limites próximos), por descida
// coordenada a coordenada (convexo, dimensão pequena).
V multiplicadores(const V& gf, const std::vector<V>& J, const V& c, const V& xopt, double delta) {
  const int n = tam(gf), m = tam(c);
  V lam(static_cast<size_t>(m), 0.0);
  std::vector<V> cols;
  std::vector<int> idx;  // índice da restrição não linear (ou -1 para limites)
  for (int i = 0; i < m; ++i)
    if (c[static_cast<size_t>(i)] + norma(J[static_cast<size_t>(i)]) * delta >= 0) {
      cols.push_back(J[static_cast<size_t>(i)]);
      idx.push_back(i);
    }
  for (int i = 0; i < n; ++i) {
    V e(static_cast<size_t>(n), 0.0);
    if (xopt[static_cast<size_t>(i)] <= delta) {
      e[static_cast<size_t>(i)] = -1.0;
      cols.push_back(e);
      idx.push_back(-1);
    }
    if (1.0 - xopt[static_cast<size_t>(i)] <= delta) {
      e[static_cast<size_t>(i)] = 1.0;
      cols.push_back(e);
      idx.push_back(-1);
    }
  }
  V mu(cols.size(), 0.0), r = gf;
  for (int sweep = 0; sweep < 500; ++sweep) {
    double mudou = 0;
    for (size_t j = 0; j < cols.size(); ++j) {
      const double den = dot(cols[j], cols[j]);
      if (den <= 0) continue;
      const double novo = std::max(0.0, mu[j] - dot(cols[j], r) / den);
      const double dl = novo - mu[j];
      if (dl != 0) r = axpy(r, dl, cols[j]);
      mu[j] = novo;
      mudou = std::max(mudou, std::fabs(dl));
    }
    if (mudou < 1e-14) break;
  }
  for (size_t j = 0; j < cols.size(); ++j)
    if (idx[j] >= 0) lam[static_cast<size_t>(idx[j])] = mu[j];
  return lam;
}

struct PontoAv {
  bool ok = false;
  bool sem_orcamento = false;
  double f = 0;
  V c;
};

}  // namespace

ResultadoBL cobyqa(Avaliador& av, const Vetor& x0, const Avaliacao& a0, const ParamCOBYQA& p, int limite_sims) {
  ResultadoBL res{x0, a0, 0, ""};
  const int n = av.dimensao();
  const V& lo = av.inferior();
  const V& hi = av.superior();
  auto para_x = [&](const V& u) {
    V x(static_cast<size_t>(n));
    for (size_t i = 0; i < x.size(); ++i) x[i] = lo[i] + u[i] * (hi[i] - lo[i]);
    return x;
  };
  auto clip = [](V u) {
    for (double& v : u) v = std::min(1.0, std::max(0.0, v));
    return u;
  };
  V u0(static_cast<size_t>(n));
  for (size_t i = 0; i < u0.size(); ++i) {
    const double w = hi[i] - lo[i];
    u0[i] = w > 0 ? (x0[i] - lo[i]) / w : 0.0;
  }
  u0 = clip(u0);

  double rho = std::min(p.rho_ini, 0.25);  // com ρ <= 1/4 há sempre espaço para x0 ± ρ e 2ρ dentro da caixa
  const double rho_fim = std::min(p.rho_fim, rho);
  int m = -1;  // número de restrições (definido pelo primeiro ponto válido)
  bool parar = false;

  auto valido = [&](const Avaliacao& a) {
    if (!std::isfinite(a.f)) return false;
    if (m >= 0 && tam(a.g) != m) return false;
    for (double v : a.g)
      if (!std::isfinite(v)) return false;
    return true;
  };
  // Avalia um ponto normalizado; ponto inválido (geometria rejeitada, f não finito, restrições
  // de tamanho errado) volta com ok = false e é tratado como muito ruim pelo chamador.
  auto avalia = [&](const V& u) {
    PontoAv pt;
    if (av.simulacoes() >= limite_sims || av.esgotado()) {
      parar = true;
      pt.sem_orcamento = true;
      return pt;
    }
    const V x = para_x(u);
    const Avaliacao a = av.avaliar1(x);
    if (std::isfinite(a.f) && deb_melhor(a, res.a)) {
      res.a = a;
      res.x = x;
    }
    if (!valido(a)) return pt;
    if (m < 0) m = tam(a.g);
    pt.ok = true;
    pt.f = a.f;
    pt.c = a.g;
    return pt;
  };

  // ---- Conjunto de interpolação inicial (Seção 5.2): x0 e x0 ± ρ e_i (deslocados se na fronteira).
  int npt = p.npt > 0 ? p.npt : 2 * n + 1;
  npt = std::max(n + 2, std::min(npt, (n + 1) * (n + 2) / 2));
  std::vector<V> Y;
  std::vector<double> F;
  std::vector<V> C;
  std::vector<char> pt_ok;
  {
    V dp(static_cast<size_t>(n)), dm(static_cast<size_t>(n));
    for (size_t i = 0; i < dp.size(); ++i) {
      if (u0[i] + rho > 1.0) {
        dp[i] = -rho;
        dm[i] = -2 * rho;
      } else if (u0[i] - rho < 0.0) {
        dp[i] = rho;
        dm[i] = 2 * rho;
      } else {
        dp[i] = rho;
        dm[i] = -rho;
      }
    }
    std::vector<V> pts;
    pts.push_back(u0);
    for (int i = 0; i < n && static_cast<int>(pts.size()) < npt; ++i) {
      V u = u0;
      u[static_cast<size_t>(i)] += dp[static_cast<size_t>(i)];
      pts.push_back(u);
    }
    for (int i = 0; i < n && static_cast<int>(pts.size()) < npt; ++i) {
      V u = u0;
      u[static_cast<size_t>(i)] += dm[static_cast<size_t>(i)];
      pts.push_back(u);
    }
    for (int i = 0; i < n; ++i)
      for (int j = i + 1; j < n && static_cast<int>(pts.size()) < npt; ++j) {
        V u = u0;
        u[static_cast<size_t>(i)] += dp[static_cast<size_t>(i)];
        u[static_cast<size_t>(j)] += dp[static_cast<size_t>(j)];
        pts.push_back(u);
      }
    for (size_t k = 0; k < pts.size(); ++k) {
      PontoAv pt;
      if (k == 0) {
        if (valido(a0)) {
          m = tam(a0.g);
          pt.ok = true;
          pt.f = a0.f;
          pt.c = a0.g;
        }
      } else {
        pt = avalia(pts[k]);
        if (pt.sem_orcamento) {
          res.motivo = "orcamento";
          return res;
        }
      }
      Y.push_back(pts[k]);
      F.push_back(pt.f);
      C.push_back(pt.c);
      pt_ok.push_back(pt.ok ? 1 : 0);
    }
  }
  if (m < 0) {  // nenhum ponto válido
    res.motivo = "sem_ponto_valido";
    return res;
  }
  // Pontos inválidos do conjunto inicial ganham valores ruins (pior valor válido + folga).
  {
    double fmax = -kInf, fmin = kInf;
    V cmax(static_cast<size_t>(m), -kInf);
    for (size_t k = 0; k < Y.size(); ++k) {
      if (!pt_ok[k]) continue;
      fmax = std::max(fmax, F[k]);
      fmin = std::min(fmin, F[k]);
      for (size_t i = 0; i < cmax.size(); ++i) cmax[i] = std::max(cmax[i], C[k][i]);
    }
    for (size_t k = 0; k < Y.size(); ++k) {
      if (pt_ok[k]) continue;
      F[k] = fmax + (fmax - fmin) + 1.0;
      C[k].assign(static_cast<size_t>(m), 0.0);
      for (size_t i = 0; i < cmax.size(); ++i) C[k][i] = cmax[i] + std::max(1.0, std::fabs(cmax[i]));
    }
  }

  // ---- Estado do método.
  double sigma = 0;  // penalidade da função de mérito
  double delta = rho;
  Quad fq(n);
  std::vector<Quad> cq(static_cast<size_t>(m), Quad(n));
  bool modo_geo = false, pedir_red = false;
  int recups = 0;

  auto merito = [&](double f, const V& c) { return f + sigma * viol_norma(c); };
  auto reduzir_rho = [&]() {  // Seção 6.4: ρ cai por fatores 0,1 / média geométrica / ρ_fim
    if (rho <= rho_fim) return false;
    const double antigo = rho;
    if (rho > 250 * rho_fim) rho *= 0.1;
    else if (rho > 16 * rho_fim) rho = std::sqrt(rho * rho_fim);
    else rho = rho_fim;
    delta = std::max(0.5 * antigo, rho);
    return true;
  };

  const long iter_max = 200000;
  while (!parar && res.iteracoes < iter_max) {
    ++res.iteracoes;
    if (av.simulacoes() >= limite_sims || av.esgotado()) {
      res.motivo = "orcamento";
      break;
    }

    size_t kopt = 0;
    for (size_t k = 1; k < Y.size(); ++k) {
      const double mk = merito(F[k], C[k]), mo = merito(F[kopt], C[kopt]);
      if (mk < mo || (mk == mo && viol_norma(C[k]) < viol_norma(C[kopt]))) kopt = k;
    }
    const V xo = Y[kopt];

    Interp ip;
    ip.monta(Y, xo);
    if (!ip.ok) {  // conjunto degenerado: troca o ponto mais distante por xo ± ρ e_j
      if (++recups > 50) {
        res.motivo = "degenerado";
        break;
      }
      size_t kf = (kopt == 0) ? 1 : 0;
      for (size_t k = 0; k < Y.size(); ++k)
        if (k != kopt && norma(menos(Y[k], xo)) > norma(menos(Y[kf], xo))) kf = k;
      V u = xo;
      const size_t j = static_cast<size_t>(recups) % static_cast<size_t>(n);
      u[j] += (u[j] + rho <= 1.0 && recups % 2 == 0) ? rho : (u[j] - rho >= 0.0 ? -rho : rho);
      const PontoAv pt = avalia(clip(u));
      if (pt.ok) {
        Y[kf] = clip(u);
        F[kf] = pt.f;
        C[kf] = pt.c;
      }
      continue;
    }

    // ---- Modelos (Seção 5.1): m_novo = m_ant + interpolante de norma mínima dos resíduos, ou
    // seja, mínima variação da Hessiana em relação ao modelo anterior.
    auto atualiza = [&](Quad& q, const std::function<double(size_t)>& valor) {
      q.recentra(xo);
      V r(static_cast<size_t>(ip.npt + n + 1), 0.0);
      for (size_t k = 0; k < Y.size(); ++k) r[k] = valor(k) - q.val(Y[k]);
      const Quad dq = ip.poli(ip.lu.resolve(r));
      q.c += dq.c;
      q.g = axpy(q.g, 1.0, dq.g);
      for (size_t i = 0; i < q.H.a.size(); ++i) q.H.a[i] += dq.H.a[i];
    };
    atualiza(fq, [&](size_t k) { return F[k]; });
    for (size_t i = 0; i < cq.size(); ++i) atualiza(cq[i], [&](size_t k) { return C[k][i]; });

    double dmax = 0;
    for (const auto& y : Y) dmax = std::max(dmax, norma(menos(y, xo)));

    // Insere `u` substituindo o ponto de maior peso |ℓ_k(u)|·max(1, (dist_k/Δ)²)² (Seção 5.2);
    // se `k_fixo >= 0`, substitui exatamente esse ponto.
    auto insere = [&](const V& u, const PontoAv& pt, int k_fixo, bool forca) {
      const V z = ip.lu.resolve(ip.rhs_ponto(u));
      int kb = -1;
      double wb = 0;
      if (k_fixo >= 0) {
        kb = k_fixo;
        wb = std::fabs(z[static_cast<size_t>(kb)]);
      } else {
        const double dref = std::max(delta, rho);
        for (size_t k = 0; k < Y.size(); ++k) {
          if (k == kopt) continue;
          const double dk = norma(menos(Y[k], xo)) / dref;
          const double w = std::fabs(z[k]) * std::max(1.0, dk * dk * dk * dk);
          if (std::fabs(z[k]) > 1e-8 && w > wb) {
            wb = w;
            kb = static_cast<int>(k);
          }
        }
      }
      if (kb < 0) return;
      const bool melhora = merito(pt.f, pt.c) < merito(F[kopt], C[kopt]);
      if (!(forca || melhora || wb > 1.0)) return;
      Y[static_cast<size_t>(kb)] = u;
      F[static_cast<size_t>(kb)] = pt.f;
      C[static_cast<size_t>(kb)] = pt.c;
    };

    // ---- Passo de melhoria de geometria (Seção 5.2 / 6.4): substitui o ponto mais distante por
    // um que maximiza |ℓ_k| dentro de ρ (TCG nos dois sinais + extremos da reta xo–y_k).
    auto passo_geometria = [&]() {
      size_t kf = (kopt == 0) ? 1 : 0;
      for (size_t k = 0; k < Y.size(); ++k)
        if (k != kopt && norma(menos(Y[k], xo)) > norma(menos(Y[kf], xo))) kf = k;
      V ek(static_cast<size_t>(ip.npt + n + 1), 0.0);
      ek[kf] = 1.0;
      const Quad lk = ip.poli(ip.lu.resolve(ek));
      const auto R = restricoes_caixa(xo);
      const V zero(static_cast<size_t>(n), 0.0);
      std::vector<V> cands;
      for (double s : {1.0, -1.0}) {
        V g = lk.g;
        for (double& v : g) v *= -s;
        Mat H = lk.H;
        for (double& v : H.a) v *= -s;
        cands.push_back(qp_tcg(g, H, R, rho, zero));
      }
      V ud = menos(Y[kf], xo);
      const double nd = norma(ud);
      for (double& v : ud) v /= nd;
      for (double s : {1.0, -1.0}) {
        double a = rho;
        for (size_t i = 0; i < ud.size(); ++i) {
          const double si = s * ud[i];
          if (si > 1e-14) a = std::min(a, (1.0 - xo[i]) / si);
          if (si < -1e-14) a = std::min(a, xo[i] / -si);
        }
        cands.push_back(axpy(zero, s * std::max(a, 0.0), ud));
      }
      double best = 0;
      V ub;
      for (const auto& d : cands) {
        const V u = clip(axpy(xo, 1.0, d));
        const double v = std::fabs(lk.val(u));
        if (v > best) {
          best = v;
          ub = u;
        }
      }
      if (best < 1e-8) return false;
      const PontoAv pt = avalia(ub);
      if (pt.sem_orcamento || !pt.ok) return false;
      insere(ub, pt, static_cast<int>(kf), true);
      return true;
    };

    if (modo_geo && dmax > 2 * delta) {
      if (!passo_geometria()) {
        modo_geo = false;
        pedir_red = true;
      }
      continue;
    }
    modo_geo = false;
    if (pedir_red) {
      pedir_red = false;
      if (!reduzir_rho()) {
        res.motivo = "rho_fim";
        break;
      }
      continue;
    }

    // ---- Passo SQP de Byrd-Omojokun (Seção 6.2).
    const V& gf = fq.g;
    V c(static_cast<size_t>(m));
    std::vector<V> J(static_cast<size_t>(m));
    for (size_t i = 0; i < cq.size(); ++i) {
      c[i] = cq[i].c;
      J[i] = cq[i].g;
    }
    const double v0 = viol_norma(c);
    const double delta_ant = delta;
    const V dn = passo_normal(c, J, xo, 0.8 * delta);
    const V lam = multiplicadores(gf, J, c, xo, delta);
    Mat HL = fq.H;
    for (size_t i = 0; i < cq.size(); ++i)
      for (size_t k = 0; k < HL.a.size(); ++k) HL.a[k] += lam[i] * cq[i].H.a[k];
    const V d = passo_tangencial(gf, HL, c, J, dn, xo, delta);
    const double nd = norma(d);

    // ---- Redução prevista e penalidade (Seção 6.3): df = redução do modelo de f; dv = redução da
    // violação linearizada. σ é aumentado até df + (1-τ) σ dv >= 0 e σ >= 1,1 ||λ||.
    const double df = -(dot(gf, d) + 0.5 * dot(d, mv(fq.H, d)));
    V cl = c;
    for (size_t i = 0; i < cl.size(); ++i) cl[i] += dot(J[i], d);
    const double dv = v0 - viol_norma(cl);
    const double tau = 0.1;
    if (dv > 1e-14 && df + (1 - tau) * sigma * dv < 0) sigma = std::max(sigma, 1.5 * (-df) / ((1 - tau) * dv));
    sigma = std::max(sigma, 1.1 * norma(lam));
    const double pred = df + sigma * dv;

    auto falha = [&]() {
      modo_geo = true;
      pedir_red = delta_ant <= rho * (1 + 1e-9);
    };
    const bool curto = nd < 0.5 * rho && !(v0 > 0 && dv > 0.5 * v0);
    if (curto || pred <= 1e-14 * std::max(1.0, std::fabs(F[kopt]))) {
      delta = std::max(rho, 0.5 * delta_ant);
      falha();
      continue;
    }
    const V un = clip(axpy(xo, 1.0, d));
    const PontoAv pt = avalia(un);
    if (pt.sem_orcamento) {
      res.motivo = "orcamento";
      break;
    }
    if (!pt.ok) {  // ponto inválido: rejeita o passo e reduz a região de confiança
      delta = std::max(rho, 0.5 * delta_ant);
      falha();
      continue;
    }
    const double real = merito(F[kopt], C[kopt]) - merito(pt.f, pt.c);
    const double razao = real / pred;
    if (razao < 0.1) delta = 0.5 * delta_ant;
    else if (razao < 0.7) delta = std::max(0.5 * delta_ant, nd);
    else delta = std::min(std::max(delta_ant, 2 * nd), 1.0);
    delta = std::max(delta, rho);
    insere(un, pt, -1, false);
    if (razao < 0.1) {
      falha();
    } else {
      modo_geo = false;
      pedir_red = false;
    }
  }
  if (res.motivo.empty()) res.motivo = parar ? "orcamento" : "iter_max";
  return res;
}

}  // namespace aletas
