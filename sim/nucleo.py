"""Núcleo de simulação com RocketPy (único código Python do projeto).

Monta o foguete de uma instância (``instancias/<nome>/foguete.py``) trocando a aleta
original pela aleta candidata enviada pelo programa C++, simula o voo até o apogeu e
devolve as grandezas brutas do voo. Toda a análise (objetivo, restrições, flutter,
massa e arrasto das aletas) é feita no C++; aqui só se aplica o que o C++ calculou.
"""

from __future__ import annotations

import importlib.util
import json
import math
import time
from pathlib import Path

import numpy as np
from rocketpy import Flight, Function, SolidMotor

RAIZ = Path(__file__).resolve().parent.parent
GRADE_MACH = np.round(np.arange(0.0, 3.0001, 0.02), 4)


def diretorio_instancia(nome: str) -> Path:
    d = Path(nome)
    return d if d.is_dir() else RAIZ / "instancias" / nome


def carregar_instancia(nome: str):
    """Importa ``foguete.py`` e lê ``instancia.json`` da instância."""
    d = diretorio_instancia(nome)
    spec = importlib.util.spec_from_file_location(f"instancia_{d.name}", d / "foguete.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    meta = json.loads((d / "instancia.json").read_text(encoding="utf-8"))
    return mod, meta


class Ajuste:
    """Intermediário entre ``foguete.py`` e o candidato.

    ``foguete.py`` passa por aqui os valores do exemplo original (massa, CG, inércia,
    curvas de arrasto e aletas). Sem candidato, devolve exatamente o original, o que
    reproduz o exemplo. Com candidato, devolve os valores já ajustados pelo C++.
    """

    def __init__(self, candidato: dict | None = None, capturar_base: bool = True):
        self.c = candidato or {}
        self.capturar_base = capturar_base
        self.base: dict = {}
        self.aleta = None

    def massa(self, m):
        if self.capturar_base:
            self.base["massa"] = m
        return self.c.get("massa", m)

    def cg(self, x):
        if self.capturar_base:
            self.base["cg_sem_motor"] = x
        return self.c.get("cg_sem_motor", x)

    def inercia(self, inercia):
        if self.capturar_base:
            self.base["inercia"] = list(inercia)
        return tuple(self.c.get("inercia", inercia))

    def arrasto(self, fonte, tipo: str):
        dcd = self.c.get("delta_cd")
        if not dcd and not self.capturar_base:
            return fonte
        if isinstance(fonte, Function):
            base = fonte
        elif isinstance(fonte, str) and fonte.lower().endswith(".csv"):
            # Igual ao Rocket do RocketPy para CSV (Mach, Cd): linear, extrapolação constante.
            base = Function(fonte, interpolation="linear", extrapolation="constant")
        else:
            base = Function(fonte)
        if self.capturar_base:
            self.base[f"arrasto_{tipo}"] = [float(base(m)) for m in GRADE_MACH]
        if not dcd:
            return fonte
        grade = np.asarray(dcd["mach"], dtype=float)
        # União da grade do C++ com os pontos da curva original, para não perder detalhes
        # da curva (ex.: pico transônico) ao reamostrar.
        x_orig = getattr(base, "x_array", None)
        mach = np.unique(np.concatenate([grade, np.asarray(x_orig, dtype=float)])
                         if x_orig is not None else grade)
        cd = np.array([base(m) for m in mach]) + np.interp(mach, grade,
                                                           np.asarray(dcd["cd"], dtype=float))
        # Curvas com Mach repetido (ex.: Erebus, Cavour) dão NaN exatamente nesses pontos
        # também no RocketPy; o voo original nunca cai neles, então são descartados.
        ok = np.isfinite(cd)
        mach, cd = mach[ok], cd[ok]
        return Function(np.column_stack([mach, cd]), "Mach", "Cd",
                        interpolation="linear", extrapolation="constant")

    def aletas(self, rocket, **orig):
        if self.capturar_base:
            self.base["aletas"] = {k: v for k, v in orig.items() if k != "airfoil"}
            self.base["aletas"]["aerofolio"] = orig.get("airfoil") is not None
        cand = self.c.get("aletas")
        # Raio de referência próprio da aleta original (ex.: NDRT) vale também para a candidata.
        extra = {"radius": orig["radius"]} if orig.get("radius") is not None else {}
        if cand is None:
            self.aleta = rocket.add_trapezoidal_fins(**orig)
        elif cand["tipo"] == "trapezoidal":
            self.aleta = rocket.add_trapezoidal_fins(
                n=orig["n"], span=cand["span"], root_chord=cand["root_chord"],
                tip_chord=cand["tip_chord"], sweep_length=cand["sweep_length"],
                position=cand["posicao"], cant_angle=orig.get("cant_angle", 0.0), **extra)
        else:
            self.aleta = rocket.add_free_form_fins(
                n=orig["n"], shape_points=[tuple(p) for p in cand["pontos"]],
                position=cand["posicao"], cant_angle=orig.get("cant_angle", 0.0), **extra)
        return self.aleta


class Instancia:
    """Ambiente e motor carregados uma vez; cada simulação remonta só o foguete."""

    def __init__(self, nome: str):
        self.mod, self.meta = carregar_instancia(nome)
        self.env = self.mod.ambiente()
        self.motor = self.mod.motor()

    def descrever(self) -> dict:
        aj = Ajuste(None)
        rocket = self.mod.foguete(self.motor, aj)
        a = aj.aleta
        return {
            "base": aj.base,
            "grade_mach": GRADE_MACH.tolist(),
            "raio": rocket.radius,
            "orientacao": rocket.coordinate_system_orientation,
            "aleta_original": {"area": a.Af, "span": a.span, "root_chord": a.root_chord},
            "meta": self.meta,
        }

    def simular(self, candidato: dict | None = None, passo_fino: bool = False,
                flutter: dict | None = None, n_amostras: int = 200,
                semente_ruido: int | None = None) -> dict:
        t0 = time.perf_counter()
        # Só descrever() precisa dos valores originais; cada candidato já traz
        # esses dados do C++. Evita registrar e amostrar as curvas a cada voo.
        aj = Ajuste(candidato, capturar_base=False)
        rocket = self.mod.foguete(self.motor, aj)
        if semente_ruido is not None:
            for indice, paraquedas in enumerate(rocket.parachutes):
                paraquedas._set_noise_seed(semente_ruido + indice)
        # Triagem: foguete estaticamente instável na partida (SM(0) < 0) é inviável e o
        # integrador pode levar minutos tumbando; devolve só a margem estática. É seguro porque,
        # nas 12 instâncias aprovadas, a SM sobe no máximo 0,23 cal entre a ignição e a saída do
        # trilho, bem menos que SM_min = 1,5.
        sm0 = float(rocket.static_margin(0))
        if sm0 < 0:
            ts_q = np.linspace(0.0, float(self.motor.burn_out_time), 60)
            sm = np.array([rocket.static_margin(t) for t in ts_q])
            return {"pre_triagem": True, "sm_trilho": sm0, "sm_min": float(sm.min()),
                    "sm_max": float(sm.max()), "area_aleta": float(aj.aleta.Af),
                    "tempo_s": time.perf_counter() - t0}
        kw = dict(self.mod.VOO)
        eom_padrao = "solid_propulsion" if isinstance(self.motor, SolidMotor) else "standard"
        kw.setdefault("equations_of_motion", eom_padrao)
        kw.setdefault("ode_solver", "RK45")
        kw["terminate_on_apogee"] = True
        n_sm = 60
        if passo_fino:  # validação: passo menor e amostragem 10x mais densa das restrições
            kw["max_time_step"] = 0.01
            n_sm = 600
            n_amostras = max(n_amostras, 2000)
        fl = Flight(rocket=rocket, environment=self.env, **kw)

        t_ap = float(fl.apogee_time)
        t_tr = float(fl.out_of_rail_time)
        t_q = float(min(self.motor.burn_out_time, t_ap))
        ts_sm = np.linspace(t_tr, max(t_q, t_tr), n_sm)
        sm = np.array([rocket.static_margin(t) for t in ts_sm])
        ts = np.linspace(0.0, t_ap, n_amostras)
        z = np.array([fl.z(t) for t in ts])
        # No modelo do RocketPy, aletas simétricas sem cant não geram rolamento.
        # Nesse caso, não é necessário amostrar a taxa de rolamento no voo todo.
        cant = float(getattr(aj.aleta, "cant_angle", 0.0))
        p_max_hz = 0.0
        if abs(cant) > 1e-12:
            w3 = np.array([fl.w3(t) for t in ts])
            p_max_hz = float(np.abs(w3).max() / (2 * math.pi))
        r = {
            "apogeu": float(fl.apogee - self.env.elevation),
            "t_apogeu": t_ap,
            "t_trilho": t_tr,
            "t_queima": float(self.motor.burn_out_time),
            "v_trilho": float(fl.out_of_rail_velocity),
            "sm_trilho": float(rocket.static_margin(t_tr)),
            "sm_min": float(sm.min()),
            "sm_max": float(sm.max()),
            "v_max": float(fl.max_speed),
            "mach_max": float(fl.max_mach_number),
            "p_max_hz": p_max_hz,
            "area_aleta": float(aj.aleta.Af),
            "serie": {
                "t": ts.tolist(),
                "mach": [float(fl.mach_number(t)) for t in ts],
                "pressao": [float(self.env.pressure(h)) for h in z],
            },
        }
        if semente_ruido is not None:
            r["eventos_paraquedas"] = [(float(t), paraquedas.name)
                                        for t, paraquedas in fl.parachute_events]
        if flutter and type(aj.aleta).__name__ == "TrapezoidalFins":
            # conferência com a função do próprio RocketPy (ela só aceita trapezoidais)
            from rocketpy.utilities import fin_flutter_analysis
            mach_flutter, _ = fin_flutter_analysis(flutter["espessura"], flutter["G"], fl,
                                                    see_prints=False, see_graphs=False)
            tt = np.linspace(t_tr, t_ap, n_amostras)
            # A Function retornada por fin_flutter_analysis interpola o quociente entre nós;
            # o spline pode cruzar zero embora os dois Mach sejam positivos. Recalcula a razão
            # pontualmente, como v_flutter/v, para medir o mínimo físico sem o overshoot.
            mach_voo = np.array([float(fl.mach_number(t)) for t in tt])
            mach_flutter_t = np.array([float(mach_flutter(t)) for t in tt])
            validos = np.isfinite(mach_voo) & (mach_voo > 0) & np.isfinite(mach_flutter_t)
            if not validos.any():
                raise ValueError("sem amostras positivas de Mach para conferir flutter")
            sf = mach_flutter_t[validos] / mach_voo[validos]
            r["rocketpy_flutter_sf_min"] = float(sf.min())
        r["tempo_s"] = time.perf_counter() - t0
        return r
