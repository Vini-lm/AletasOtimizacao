"""Mede a matriz de concorrência e compara os pilotos de referência e otimizado."""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import os
import re
import statistics
import subprocess
import time
from pathlib import Path

METRICA = re.compile(r"^\[(\w+)\] tempo_s=(\S+) ocupacao_workers=(\S+)$", re.MULTILINE)
PADRAO = (10, 6)


def salvar(path, dados):
    provisoria = path.with_suffix(".tmp")
    provisoria.write_text(json.dumps(dados, indent=2) + "\n", encoding="utf-8")
    provisoria.replace(path)


def ler(path):
    return json.loads(path.read_text(encoding="utf-8"))


def ambiente(raiz, trabalho, variante):
    estrutura = trabalho / "raiz"
    estrutura.mkdir(exist_ok=True)
    for nome in ("sim", "instancias"):
        link = estrutura / nome
        if not link.is_symlink():
            link.symlink_to(raiz / nome, target_is_directory=True)
    diretorio_mpl = trabalho / "matplotlib"
    diretorio_mpl.mkdir(exist_ok=True)
    return {
        **os.environ,
        "ALETAS_RAIZ": str(estrutura),
        "ALETAS_PYTHON": str(raiz / ".venv/bin/python"),
        "PYTHONPATH": str(variante),
        "MPLCONFIGDIR": str(diretorio_mpl),
    }


def verificacao(saida, config):
    esperadas = {
        (instancia, rep, metodo, str(semente))
        for instancia, rep, metodo in itertools.product(
            config["instancias"], config["representacoes"], config["metodos"]
        )
        for semente in ([0] if metodo == "original" else config["sementes"])
    }
    colunas = ("instancia", "representacao", "metodo", "semente")
    with (saida / "resumo.csv").open(newline="", encoding="utf-8") as arquivo:
        linhas = list(csv.DictReader(arquivo))
    encontradas = {tuple(linha[coluna] for coluna in colunas) for linha in linhas}
    if encontradas != esperadas or len(linhas) != len(esperadas):
        faltam = sorted(esperadas - encontradas)
        sobram = sorted(encontradas - esperadas)
        raise RuntimeError(
            f"resumo incorreto: {faltam=} {sobram=} linhas={len(linhas)}"
        )
    somatorio = 0
    encerradas_antes = 0
    for linha in linhas:
        chave = tuple(linha[coluna] for coluna in colunas)
        limite = 1 if linha["metodo"] == "original" else config["orcamento"]
        simulacoes = int(linha["simulacoes"])
        if int(linha["orcamento"]) != limite or not (1 <= simulacoes <= limite):
            raise RuntimeError(f"orçamento inconsistente em {chave}: {linha}")
        caminho = saida / "convergencia" / ("_".join(chave) + ".csv")
        with caminho.open(newline="", encoding="utf-8") as arquivo:
            contagens = [int(ponto["simulacoes"]) for ponto in csv.DictReader(arquivo)]
        if contagens != list(range(1, simulacoes + 1)):
            raise RuntimeError(f"convergência inconsistente em {caminho}")
        if not linha["x"]:
            raise RuntimeError(f"sem candidato final em {chave}")
        somatorio += simulacoes
        encerradas_antes += simulacoes < limite
    return {
        "execucoes": len(linhas),
        "simulacoes": somatorio,
        "paradas_antecipadas": encerradas_antes,
    }


def rodar(contexto, variante, config, nome, comparavel=True):
    config = {**config, "nome": nome}
    saida = Path(variante["ALETAS_RAIZ"]) / "resultados/experimentos" / nome
    arq = contexto["trabalho"] / f"{nome}.json"
    log = contexto["trabalho"] / f"{nome}.log"
    arq_metricas = contexto["trabalho"] / f"{nome}-metricas.json"
    arq_tempo = contexto["trabalho"] / f"{nome}-tempo.json"
    nome_rocketpy = variante["PYTHONPATH"]

    if arq.exists() and ler(arq) != config:
        raise RuntimeError(f"configuração diferente em {arq}; use outro prefixo")
    if arq_metricas.exists():
        metricas = ler(arq_metricas)
        if metricas["rocketpy_import_dir"] != nome_rocketpy:
            raise RuntimeError(f"versão do RocketPy diferente em {arq_metricas}")
        verificacao(saida, config)
        if comparavel and not metricas["medicao_integral"]:
            return rodar(contexto, variante, config, nome + "_remedicao")
        return metricas

    retomando = log.exists()
    if arq_tempo.exists():
        tempo = ler(arq_tempo)
        if tempo["rocketpy_import_dir"] != nome_rocketpy:
            raise RuntimeError(f"versão do RocketPy diferente em {arq_tempo}")
    else:
        tempo = {"tempo_s": 0.0, "rocketpy_import_dir": nome_rocketpy}
    salvar(arq, config)
    salvar(arq_tempo, tempo)
    estado = "Retomando" if retomando else "Rodando"
    print(
        f"{estado} {nome} ({config['processos']}/{config['execucoes_paralelas']})",
        flush=True,
    )
    inicio = time.monotonic()
    try:
        with log.open("a", encoding="utf-8") as arquivo:
            subprocess.run(
                [contexto["cli"], "rodar", "--config", arq],
                env=variante,
                stdout=arquivo,
                stderr=subprocess.STDOUT,
                check=True,
            )
    finally:
        tempo["tempo_s"] += time.monotonic() - inicio
        salvar(arq_tempo, tempo)

    resumo = verificacao(saida, config)
    ocupacoes = {
        nome_inst: (float(duracao), float(ocupacao))
        for nome_inst, duracao, ocupacao in METRICA.findall(
            log.read_text(encoding="utf-8")
        )
    }
    if not retomando and set(ocupacoes) != set(config["instancias"]):
        raise RuntimeError(
            f"logs sem métricas de ocupação para todas as instâncias em {log}"
        )
    metricas = {
        "nome": nome,
        **tempo,
        "medicao_integral": not retomando,
        "ocupacao_por_instancia": ocupacoes,
        "processos": config["processos"],
        "execucoes_paralelas": config["execucoes_paralelas"],
        **resumo,
    }
    salvar(arq_metricas, metricas)
    print(
        f"{nome}  {tempo['tempo_s']:.2f}s  {resumo['execucoes']} execuções", flush=True
    )
    if comparavel and retomando:
        print(
            f"Tempo parcial de {nome} excluído do pareamento; repetindo do início",
            flush=True,
        )
        return rodar(contexto, variante, config, nome + "_remedicao")
    return metricas


def carga(config, par, sementes, orcamento=None):
    processos, simultaneas = par
    return {
        **config,
        "processos": processos,
        "execucoes_paralelas": simultaneas,
        "sementes": sementes,
        "orcamento": orcamento or config["orcamento"],
    }


def corpus(contexto, variante, processos):
    tempos = []
    for inst, rep in itertools.product(
        contexto["config"]["instancias"], contexto["config"]["representacoes"]
    ):
        caminho = contexto["corpus"] / f"corpus-{inst}-{rep}.json"
        comando = [
            contexto["cli"],
            "bench",
            "--instancia",
            inst,
            "--representacao",
            rep,
            "--processos",
            str(processos),
            "--corpus",
            caminho,
        ]
        medida = json.loads(subprocess.check_output(comando, env=variante, text=True))
        if medida["falhas"]:
            raise RuntimeError(f"falhas no corpus {inst}/{rep}")
        tempos.append(
            {
                "instancia": inst,
                "representacao": rep,
                "tempo_s": medida["tempo_s"],
                "ocupacao": medida["ocupacao"],
                "pedidos_por_s": medida["pedidos_por_s"],
            }
        )
    return tempos


def triagem(contexto, variante, teto, orcamento):
    processos = [p for p in (8, 10, 12) if p <= teto] or [teto]
    baseline = (min(PADRAO[0], teto), PADRAO[1])
    processos = sorted(set(processos + [baseline[0]]))
    vazao = {p: corpus(contexto, variante, p) for p in processos}
    triados = []
    for p, k in itertools.product(processos, (4, 6, 8)):
        config = carga(
            contexto["config"], (p, k), contexto["config"]["sementes"][:1], orcamento
        )
        nome = f"{contexto['prefixo']}_fluxo_{p}p{k}e"
        triados.append(rodar(contexto, variante, config, nome))
    triados.sort(key=lambda m: m["tempo_s"])
    melhores = [
        (m["processos"], m["execucoes_paralelas"])
        for m in triados
        if (m["processos"], m["execucoes_paralelas"]) != baseline
    ][:2]
    return {
        "baseline": baseline,
        "melhores": melhores,
        "triados": triados,
        "corpus": vazao,
    }


def piloto(contexto, base, nova, selecao, testar_intercalacao):
    baseline = tuple(selecao["baseline"])
    casos = [("base", base, baseline), ("nova", nova, baseline)]
    casos.extend(("nova", nova, tuple(par)) for par in selecao["melhores"])
    resultados = {}
    for volta in range(1, 4):
        ordem = casos if volta % 2 else list(reversed(casos))
        for nome, variante, par in ordem:
            tag = f"{nome}_{par[0]}p{par[1]}e"
            config = carga(contexto["config"], par, contexto["config"]["sementes"][:2])
            metricas = rodar(
                contexto, variante, config, f"{contexto['prefixo']}_{tag}_r{volta}"
            )
            resultados.setdefault(tag, []).append(metricas)
    medianas = {
        tag: statistics.median(m["tempo_s"] for m in ms)
        for tag, ms in resultados.items()
    }
    tag_padrao = f"nova_{baseline[0]}p{baseline[1]}e"
    tag_melhor = min(
        (tag for tag in resultados if tag.startswith("nova_")), key=medianas.get
    )
    if medianas[tag_melhor] > 0.95 * medianas[tag_padrao]:
        tag_melhor = tag_padrao
    tag_base = f"base_{baseline[0]}p{baseline[1]}e"
    escolhida = resultados[tag_melhor]
    ociosidade = {
        inst: 1
        - statistics.median(m["ocupacao_por_instancia"][inst][1] for m in escolhida)
        for inst in contexto["config"]["instancias"]
    }
    intercalada = False
    resumo_intercalado = None
    if testar_intercalacao and max(ociosidade.values()) > 0.10:
        par = (escolhida[0]["processos"], escolhida[0]["execucoes_paralelas"])
        intercalados, controles = [], []
        for volta in range(1, 4):
            for intercalar in (False, True) if volta % 2 else (True, False):
                config = carga(
                    contexto["config"], par, contexto["config"]["sementes"][:2]
                )
                config["intercalar_metodos"] = intercalar
                tag = "alternada" if intercalar else "controle"
                medicao = rodar(
                    contexto, nova, config, f"{contexto['prefixo']}_{tag}_r{volta}"
                )
                (intercalados if intercalar else controles).append(medicao)
        equivalentes = all(
            equivalencia(contexto, controle["nome"], candidata["nome"], exata=True)[
                "ok"
            ]
            for controle, candidata in zip(controles, intercalados, strict=True)
        )
        t_controle = statistics.median(m["tempo_s"] for m in controles)
        t_intercalado = statistics.median(m["tempo_s"] for m in intercalados)
        intercalada = equivalentes and t_intercalado <= 0.95 * t_controle
        resumo_intercalado = {
            "equivalencia": equivalentes,
            "tempo_controle_s": t_controle,
            "tempo_intercalado_s": t_intercalado,
            "adotada": intercalada,
            "controles": controles,
            "intercalados": intercalados,
        }
    selecionadas = intercalados if intercalada else escolhida
    equivalencias = [
        equivalencia(contexto, atual["nome"], candidata["nome"], exata=False)
        for atual, candidata in zip(resultados[tag_base], selecionadas, strict=True)
    ]
    return {
        "medianas_s": medianas,
        "rodadas": resultados,
        "escolhida": tag_melhor,
        "ganho_fracao": 1
        - statistics.median(m["tempo_s"] for m in selecionadas) / medianas[tag_base],
        "processos": escolhida[0]["processos"],
        "execucoes_paralelas": escolhida[0]["execucoes_paralelas"],
        "ociosidade_por_instancia": ociosidade,
        "intercalar_metodos": intercalada,
        "resultado_intercalacao": resumo_intercalado,
        "comparacao_com_referencia": equivalencias,
    }


def equivalencia(contexto, base, nova, exata):
    def por_chave(nome):
        caminho = (
            contexto["trabalho"] / "raiz/resultados/experimentos" / nome / "resumo.csv"
        )
        with caminho.open(newline="", encoding="utf-8") as arquivo:
            return {
                (r["instancia"], r["representacao"], r["metodo"], r["semente"]): {
                    k: v for k, v in r.items() if k != "tempo_s"
                }
                for r in csv.DictReader(arquivo)
            }

    antes, depois = por_chave(base), por_chave(nova)
    if antes.keys() != depois.keys():
        raise RuntimeError(f"execuções diferentes entre {base} e {nova}")
    dif_apogeu = 0.0
    dif_violacao = 0.0
    mudancas = {"contagem": 0, "viabilidade": 0, "vetor": 0, "linha": 0}
    for chave, a in antes.items():
        b = depois[chave]
        mudancas["contagem"] += a["simulacoes"] != b["simulacoes"]
        mudancas["viabilidade"] += a["viavel"] != b["viavel"]
        mudancas["vetor"] += a["x"] != b["x"]
        mudancas["linha"] += a != b
        if a["apogeu_m"] != b["apogeu_m"]:
            dif_apogeu = max(
                dif_apogeu, abs(float(a["apogeu_m"]) - float(b["apogeu_m"]))
            )
        if a["violacao"] != b["violacao"]:
            dif_violacao = max(
                dif_violacao, abs(float(a["violacao"]) - float(b["violacao"]))
            )
    ok = (
        mudancas["linha"] == 0
        if exata
        else (
            mudancas["viabilidade"] == 0
            and mudancas["contagem"] == 0
            and dif_apogeu <= 0.25
            and dif_violacao <= 1e-6
        )
    )
    return {
        "ok": ok,
        "alteracoes": mudancas,
        "max_delta_apogeu": dif_apogeu,
        "max_delta_violacao": dif_violacao,
    }


def testar_retomada(contexto, variante):
    config = {
        **contexto["config"],
        "metodos": ["original"],
        "sementes": contexto["config"]["sementes"][:1],
        "processos": 2,
        "execucoes_paralelas": 2,
    }
    nome = f"{contexto['prefixo']}_teste_retomada"
    rodar(contexto, variante, config, nome)
    saida = Path(variante["ALETAS_RAIZ"]) / "resultados/experimentos" / nome
    resumo = saida / "resumo.csv"
    inteiro = resumo.read_bytes()
    linhas = inteiro.splitlines(keepends=True)
    removida = linhas.pop().decode("utf-8")
    recuperavel = removida.split(",")[:4]
    curva = saida / "convergencia" / ("_".join(recuperavel) + ".csv")
    curva.unlink()
    resumo.write_bytes(b"".join(linhas))
    log = contexto["trabalho"] / f"{nome}-retomado.log"
    arq_config = contexto["trabalho"] / f"{nome}.json"
    with log.open("x", encoding="utf-8") as arquivo:
        subprocess.run(
            [contexto["cli"], "rodar", "--config", arq_config],
            env=variante,
            stdout=arquivo,
            stderr=subprocess.STDOUT,
            check=True,
        )
    verificacao(saida, config)
    if resumo.read_bytes().splitlines(keepends=True)[:-1] != linhas:
        raise RuntimeError("retomada alterou linhas já concluídas")
    print("Retomada recompôs uma execução sem repetir as concluídas", flush=True)


def principal():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fase", choices=("triagem", "piloto", "final"))
    parser.add_argument("--raiz", type=Path, default=Path.cwd())
    parser.add_argument("--trabalho", type=Path, required=True)
    parser.add_argument("--corpus", type=Path, required=True)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--nova", type=Path, required=True)
    parser.add_argument("--prefixo", required=True)
    parser.add_argument("--nucleos", type=int, default=len(os.sched_getaffinity(0)))
    parser.add_argument("--orcamento-triagem", type=int, default=72)
    parser.add_argument("--testar-intercalacao", action="store_true")
    argumentos = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9_-]+", argumentos.prefixo):
        parser.error("prefixo só pode conter letras, números, hífen e sublinhado")
    raiz = argumentos.raiz.resolve()
    cli = raiz / "build/aletas"
    trabalho = argumentos.trabalho.resolve()
    trabalho.mkdir(parents=True, exist_ok=True)
    if not cli.is_file() or not all(
        (p / "rocketpy/__init__.py").is_file()
        for p in (argumentos.base, argumentos.nova)
    ):
        parser.error(
            "precisa de build/aletas e dos dois caminhos de importação do RocketPy"
        )
    if argumentos.nucleos < 1 or argumentos.orcamento_triagem < 40:
        parser.error("triagem exige pelo menos um núcleo e orçamento de 40")
    contexto = {
        "trabalho": trabalho,
        "cli": cli,
        "corpus": argumentos.corpus.resolve(),
        "prefixo": argumentos.prefixo,
        "config": ler(raiz / "experimentos/principal_reexecucao_20261206.json"),
    }
    base = ambiente(raiz, trabalho, argumentos.base.resolve())
    nova = ambiente(raiz, trabalho, argumentos.nova.resolve())
    arq_triagem = trabalho / f"{argumentos.prefixo}-triagem.json"
    arq_piloto = trabalho / f"{argumentos.prefixo}-piloto.json"
    if argumentos.fase == "triagem":
        salvar(
            arq_triagem,
            triagem(contexto, nova, argumentos.nucleos, argumentos.orcamento_triagem),
        )
    elif argumentos.fase == "piloto":
        salvar(
            arq_piloto,
            piloto(
                contexto, base, nova, ler(arq_triagem), argumentos.testar_intercalacao
            ),
        )
    else:
        resultado = ler(arq_piloto)
        if not all(caso["ok"] for caso in resultado["comparacao_com_referencia"]):
            raise RuntimeError(
                "piloto fora dos limites de equivalência; revise as métricas"
            )
        par = (resultado["processos"], resultado["execucoes_paralelas"])
        nome = f"{argumentos.prefixo}_completo"
        config = carga(contexto["config"], par, contexto["config"]["sementes"])
        if resultado["intercalar_metodos"]:
            config["intercalar_metodos"] = True
        log_ret = trabalho / f"{argumentos.prefixo}_teste_retomada-retomado.log"
        if not log_ret.exists():
            testar_retomada(contexto, nova)
        rodar(contexto, nova, config, nome, comparavel=False)
        arq_config = trabalho / f"{nome}.json"
        for etapa in ("exportar", "analisar"):
            with (trabalho / f"{nome}-{etapa}.log").open("a", encoding="utf-8") as log:
                subprocess.run(
                    [cli, etapa, "--config", arq_config],
                    env=nova,
                    check=True,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                )


if __name__ == "__main__":
    principal()
