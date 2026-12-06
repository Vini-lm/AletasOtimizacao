"""Prometheus — Western Engineering Rocketry Team — Spaceport America Cup 2022.

Cópia fiel de docs/examples/prometheus_2022_flight_sim.ipynb (RocketPy v1.14.0).
"""
from pathlib import Path

import numpy as np
from rocketpy import Environment, GenericMotor, Rocket

D = Path(__file__).resolve().parent
COMUM = D.parent / "_comum"

# O motor é sólido, mas GenericMotor não expõe essa classificação por tipo.
VOO = dict(inclination=80, heading=75, rail_length=5.18,
           equations_of_motion="solid_propulsion")


def ambiente():
    env = Environment(latitude=32.939377, longitude=-106.911986, elevation=1401)
    env.set_date(date=(2023, 6, 24, 9), timezone="America/Denver")
    env.set_atmospheric_model(
        type="Reanalysis",
        file=str(COMUM / "clima/spaceport_america_pressure_levels_2023_hourly.nc"),
        dictionary="ECMWF")
    env.max_expected_height = 6000
    return env


def motor():
    return GenericMotor(thrust_source=str(COMUM / "motores/Cesaroni_7579M1520-P.eng"),
                        burn_time=4.897, propellant_initial_mass=3.737, dry_mass=2.981,
                        chamber_radius=0.064, chamber_height=0.548, chamber_position=0.274,
                        nozzle_radius=0.027)


_PONTOS = [(0.15, 0.422), (0.45, 0.38), (0.77, 0.32), (0.82, 0.3), (0.88, 0.3),
           (0.94, 0.32), (0.99, 0.37), (1.04, 0.44), (1.24, 0.43), (1.33, 0.42),
           (1.49, 0.39)]


def prometheus_cd_at_ma(mach):
    """Curva de arrasto do exemplo (interpolação linear por trechos, constante fora)."""
    xs, ys = zip(*_PONTOS)
    return float(np.interp(mach, xs, ys))


def foguete(mot, aj):
    r = Rocket(radius=0.06985, mass=aj.massa(13.93), inertia=aj.inercia((4.87, 4.87, 0.05)),
               power_off_drag=aj.arrasto(prometheus_cd_at_ma, "off"),
               power_on_drag=aj.arrasto(lambda x: prometheus_cd_at_ma(x) * 1.02, "on"),
               center_of_mass_without_motor=aj.cg(0.9549),
               coordinate_system_orientation="tail_to_nose")
    r.set_rail_buttons(0.69, 0.21, 60)
    r.add_motor(motor=mot, position=0)
    r.add_nose(length=0.742, kind="Von Karman", position=2.229)
    aj.aletas(r, n=3, span=0.13, root_chord=0.268, tip_chord=0.136, position=0.273,
              sweep_length=0.066)
    r.add_parachute("Drogue", cd_s=1.6 * np.pi * 0.3048**2, trigger="apogee")
    r.add_parachute("Main", cd_s=2.2 * np.pi * 0.9144**2, trigger=457.2)
    return r
