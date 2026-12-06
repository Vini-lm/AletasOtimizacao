"""Processo persistente que atende o programa C++.

Uso: python sim/worker.py <instancia>

Protocolo: uma linha JSON por pedido na entrada padrão e uma linha JSON por resposta na
saída padrão. Pedidos:
  {"cmd": "descrever"}
  {"cmd": "simular", "candidato": {...} | null, "passo_fino": false, "flutter": {...}}
  {"cmd": "sair"}
Respostas: {"ok": true, ...} ou {"ok": false, "erro": "..."}.
"""

import json
import os
import sys
import traceback
import warnings

# Avisos e prints do RocketPy não podem sujar o canal de respostas.
_saida = os.fdopen(os.dup(sys.stdout.fileno()), "w", buffering=1)
sys.stdout = sys.stderr
warnings.filterwarnings("ignore")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nucleo import Instancia  # noqa: E402


def responder(obj):
    _saida.write(json.dumps(obj) + "\n")
    _saida.flush()


def main():
    try:
        inst = Instancia(sys.argv[1])
        responder({"ok": True, "pronto": True})
    except Exception as e:  # falha ao carregar a instância
        responder({"ok": False, "erro": f"carregar: {e!r}"})
        return
    for linha in sys.stdin:
        linha = linha.strip()
        if not linha:
            continue
        try:
            req = json.loads(linha)
            cmd = req.get("cmd")
            if cmd == "sair":
                break
            if cmd == "descrever":
                resp = inst.descrever()
            elif cmd == "simular":
                resp = inst.simular(req.get("candidato"), req.get("passo_fino", False),
                                    req.get("flutter"), semente_ruido=req.get("semente_ruido"))
            else:
                raise ValueError(f"comando desconhecido: {cmd}")
            resp["ok"] = True
        except Exception as e:
            traceback.print_exc()
            resp = {"ok": False, "erro": repr(e)}
        responder(resp)


if __name__ == "__main__":
    main()
