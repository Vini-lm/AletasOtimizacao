"""Valida instâncias: simula com a aleta original e compara com o apogeu publicado.

Uso: python sim/validar_instancias.py [nome ...]   (sem nomes: todas em instancias/)
Grava/atualiza resultados/validacao_instancias.csv. Critério: erro relativo <= 1%.
"""

import csv
import os
import sys
import warnings

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nucleo import RAIZ, Instancia  # noqa: E402

TOL = 0.01
ARQ = RAIZ / "resultados" / "validacao_instancias.csv"
CAMPOS = ["instancia", "apogeu_simulado_m", "apogeu_publicado_m", "erro_rel_pct",
          "aprovada", "sm_trilho_cal", "v_max_m_s", "tempo_s", "obs"]


def main():
    nomes = sys.argv[1:] or sorted(p.name for p in (RAIZ / "instancias").iterdir()
                                   if (p / "foguete.py").exists())
    linhas = {}
    if ARQ.exists():
        with open(ARQ, newline="", encoding="utf-8") as f:
            linhas = {r["instancia"]: r for r in csv.DictReader(f)}
    for nome in nomes:
        try:
            inst = Instancia(nome)
            r = inst.simular()
            pub = float(inst.meta["apogeu_publicado_m"])
            erro = abs(r["apogeu"] - pub) / pub
            linhas[nome] = {
                "instancia": nome, "apogeu_simulado_m": f"{r['apogeu']:.2f}",
                "apogeu_publicado_m": f"{pub:.2f}", "erro_rel_pct": f"{100 * erro:.3f}",
                "aprovada": "sim" if erro <= TOL else "nao",
                "sm_trilho_cal": f"{r['sm_trilho']:.3f}", "v_max_m_s": f"{r['v_max']:.2f}",
                "tempo_s": f"{r['tempo_s']:.2f}", "obs": ""}
        except Exception as e:  # registra a falha em vez de abortar o lote
            linhas[nome] = {c: "" for c in CAMPOS} | {"instancia": nome, "aprovada": "nao",
                                                      "obs": repr(e)[:200]}
        print(linhas[nome], flush=True)
    ARQ.parent.mkdir(parents=True, exist_ok=True)
    with open(ARQ, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=CAMPOS)
        w.writeheader()
        for nome in sorted(linhas):
            w.writerow(linhas[nome])


if __name__ == "__main__":
    main()
