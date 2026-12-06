// Conferência da modelagem C++ com o RocketPy, nas instâncias validadas:
// área da aleta, flutter (fin_flutter_analysis) e apogeu da aleta original pelo pipeline.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>

#include "aletas/modelo.hpp"
#include "aletas/simulador.hpp"
#include "teste.hpp"

using namespace aletas;

TESTE(conferencia_com_rocketpy) {
  const std::string arq = raiz_projeto() + "/resultados/conferencia_modelo.csv";
  std::filesystem::create_directories(raiz_projeto() + "/resultados");
  std::ofstream out(arq);
  out << "instancia,representacao,apogeu_m,area_cpp_m2,area_rocketpy_m2,erro_area_pct,"
         "sf_flutter_cpp,sf_flutter_rocketpy,erro_flutter_pct,sm_trilho,sm_min,sm_max,"
         "p_max_hz,violacao\n";
  for (const std::string nome : {"genesis", "prometheus", "lince"}) {
    Simulador sim(nome, 2);
    const json d = sim.descrever();
    CHECA(d.value("ok", false));
    const Instancia in = Instancia::de_json(nome, d);
    for (auto rep : {Representacao::Trapezoidal, Representacao::Livre}) {
      Problema pr(in, rep, in.alvos.front().second);
      const Vetor x = pr.x_original();
      json ped = pr.pedido(x);
      CHECA(!ped.is_null());
      ped["flutter"] = {{"espessura", in.t0}, {"G", in.G}};
      const json r = sim.simular(ped);
      CHECA(r.value("ok", false));
      if (!r.value("ok", false)) continue;
      const Avaliacao a = pr.avaliar_resposta(x, r);
      const double area_rp = r["area_aleta"].get<double>();
      const double e_area = 100 * std::fabs(a.area - area_rp) / area_rp;
      CHECA(e_area <= 0.5);
      double sf_rp = NAN, e_fl = NAN;
      if (r.contains("rocketpy_flutter_sf_min")) {  // a função do RocketPy só aceita trapezoidais
        sf_rp = r["rocketpy_flutter_sf_min"].get<double>();
        CHECA(std::isfinite(sf_rp));
        CHECA(sf_rp > 0.0);
        e_fl = 100 * std::fabs(a.sf_flutter - sf_rp) / std::fabs(sf_rp);
        CHECA(e_fl <= 1.0);
      } else {
        CHECA(rep == Representacao::Livre);
      }
      std::printf("  %-10s %-11s apogeu %.2f  área %.6f/%.6f  SF flutter %.3f/%.3f  "
                  "SM trilho %.2f [%.2f, %.2f]  p %.3f Hz  viol %.3f\n",
                  nome.c_str(), aletas::nome(rep).c_str(), a.apogeu, a.area, area_rp,
                  a.sf_flutter, sf_rp, a.sm_trilho, a.sm_min, a.sm_max, a.p_hz, a.violacao);
      out << nome << "," << aletas::nome(rep) << "," << a.apogeu << "," << a.area << ","
          << area_rp << "," << e_area << "," << a.sf_flutter << "," << sf_rp << "," << e_fl
          << "," << a.sm_trilho << "," << a.sm_min << "," << a.sm_max << "," << a.p_hz << ","
          << a.violacao << "\n";
    }
  }
}

int main() { return roda_testes(); }
