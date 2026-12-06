"""Congela o corpus C++ e compara resultados pareados do benchmark."""

import argparse
import csv
import itertools
import json
import statistics
from pathlib import Path

INSTANCIAS = ("genesis", "prometheus", "lince")
REPRESENTACOES = ("trapezoidal", "livre")


def ler(path):
    with path.open(encoding="utf-8") as arquivo:
        return json.load(arquivo)


def preparar(diretorio, resumo):
    with resumo.open(encoding="utf-8", newline="") as arquivo:
        finalistas = list(csv.DictReader(arquivo))
    for inst, rep in itertools.product(INSTANCIAS, REPRESENTACOES):
        pool = ler(diretorio / f"pool-{inst}-{rep}.json")["casos"]
        if not all(c["ok"] for c in pool):
            raise ValueError(f"falha no corpus de {inst}/{rep}")
        escolhidos = {tuple(pool[0]["x"]): None}
        anteriores = [
            r
            for r in finalistas
            if r["instancia"] == inst
            and r["representacao"] == rep
            and r["metodo"] != "original"
            and r["x"]
        ]
        anteriores.sort(
            key=lambda r: (r["viavel"] != "1", float(r["violacao"]), float(r["f_m"]))
        )
        for caso in anteriores[:8]:
            escolhidos[tuple(map(float, caso["x"].split(";")))] = None
        for caso in pool[1:17]:
            escolhidos[tuple(caso["x"])] = None
        voos = [c for c in pool if not c["pre_triagem"]]
        for indice in range(-4, 0):
            proximos = sorted(voos, key=lambda c: abs(c["g"][indice]))
            for caso in proximos[:8]:
                escolhidos[tuple(caso["x"])] = None
        triados = [c for c in pool if c["pre_triagem"]]
        for caso in triados[:8]:
            escolhidos[tuple(caso["x"])] = None
        for caso in pool:
            if len(escolhidos) >= 40:
                break
            escolhidos[tuple(caso["x"])] = None
        if len(escolhidos) < 40:
            raise ValueError(f"menos de 40 casos distintos em {inst}/{rep}")
        papel = diretorio / f"corpus-{inst}-{rep}.json"
        papel.write_text(
            json.dumps(list(escolhidos), indent=2) + "\n", encoding="utf-8"
        )
        print(
            f"{inst}/{rep}  {len(escolhidos)} casos, {len(triados)} pré-triados no pool"
        )


def comparar_casos(base, novo):
    delta = 0.0
    for a, b in zip(base, novo, strict=True):
        if a["x"] != b["x"] or not a["ok"] or not b["ok"]:
            raise ValueError("pedidos distintos ou falha no simulador")
        if (
            a["pre_triagem"] != b["pre_triagem"]
            or a["viavel"] != b["viavel"]
            or a.get("sm_trilho_ok") != b.get("sm_trilho_ok")
            or [g <= 1e-12 for g in a["g"]] != [g <= 1e-12 for g in b["g"]]
            or a["eventos_paraquedas"] != b["eventos_paraquedas"]
        ):
            raise ValueError(f"restrição, pré-triagem ou evento mudou para x={a['x']}")
        if not a["pre_triagem"]:
            if max(abs(a[k] - b[k]) for k in ("t_trilho", "t_apogeu")) > 1e-3:
                raise ValueError(f"horário de evento mudou para x={a['x']}")
            delta = max(delta, abs(a["apogeu"] - b["apogeu"]))
    if delta > 0.25:
        raise ValueError(f"diferença máxima de apogeu {delta:.6f} m")
    for (a, b), (c, d) in itertools.combinations(zip(base, novo, strict=True), 2):
        if a["viavel"] != c["viavel"]:
            continue
        chave, empate = ("f", 0.50) if a["viavel"] else ("violacao", 1e-6)
        antes = a[chave] - c[chave]
        depois = b[chave] - d[chave]
        if abs(antes) > empate and antes * depois <= 0:
            raise ValueError(f"ordem mudou para x={a['x']} e x={c['x']}")
    return delta


def comparar(diretorio, base, novo):
    totais_base, totais_novo = [], []
    for repeticao in range(1, 4):
        tempo_base = tempo_novo = 0
        for inst, rep in itertools.product(INSTANCIAS, REPRESENTACOES):
            sufixo = f"{inst}-{rep}-{repeticao}.json"
            a = ler(diretorio / f"{base}-{sufixo}")
            b = ler(diretorio / f"{novo}-{sufixo}")
            delta = comparar_casos(a["casos"], b["casos"])
            tempo_base += a["tempo_s"]
            tempo_novo += b["tempo_s"]
            print(
                f"{repeticao} {inst}/{rep}  {a['tempo_s']:.3f}s → {b['tempo_s']:.3f}s"
                f"  Δ apogeu ≤ {delta:.6f}m"
            )
        totais_base.append(tempo_base)
        totais_novo.append(tempo_novo)
    antes = statistics.median(totais_base)
    depois = statistics.median(totais_novo)
    print(
        f"Mediana total  {antes:.3f}s → {depois:.3f}s  redução {1 - depois / antes:.2%}"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    comandos = parser.add_subparsers(dest="cmd", required=True)
    preparar_args = comandos.add_parser("preparar")
    preparar_args.add_argument("diretorio", type=Path)
    preparar_args.add_argument("resumo", type=Path)
    comparar_args = comandos.add_parser("comparar")
    comparar_args.add_argument("diretorio", type=Path)
    comparar_args.add_argument("base")
    comparar_args.add_argument("novo")
    args = parser.parse_args()
    if args.cmd == "preparar":
        preparar(args.diretorio, args.resumo)
    else:
        comparar(args.diretorio, args.base, args.novo)


if __name__ == "__main__":
    main()
