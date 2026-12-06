"""NDRT 2020 — Notre Dame Rocket Team — NASA Student Launch 2020.

Cópia fiel de docs/examples/ndrt_2020_flight_sim.ipynb (RocketPy v1.14.0). Coordenadas
"nose_to_tail". O exemplo dá a aleta por ``sweep_angle`` (13°) e ``radius`` (raio da
transição onde ela se apoia); aqui ``sweep_length`` = tan(13°) * span, que é exatamente
a conversão feita pelo RocketPy, para o C++ ler o enflechamento correto.
"""
from pathlib import Path

import numpy as np
from rocketpy import Environment, Rocket, SolidMotor

D = Path(__file__).resolve().parent

VOO = dict(rail_length=3.353, inclination=90, heading=181)


def ambiente():
    env = Environment(gravity=9.81, latitude=41.775447, longitude=-86.572467,
                      date=(2020, 2, 23, 16), elevation=206)
    env.set_atmospheric_model(type="Reanalysis",
                              file=str(D / "dados/ndrt_2020_weather_data_ERA5.nc"),
                              dictionary="ECMWF")
    return env


def motor():
    return SolidMotor(
        thrust_source=str(D / "dados/Cesaroni_4895L1395-P.eng"), burn_time=3.433,
        dry_mass=1.848, dry_inertia=(0, 0, 0), center_of_dry_mass_position=-0.35,
        grains_center_of_mass_position=-0.35, grain_number=5, grain_separation=0.003,
        grain_density=1519.708, grain_outer_radius=0.033,
        grain_initial_inner_radius=0.015, grain_initial_height=0.12,
        nozzle_radius=0.02475, throat_radius=0.01075, interpolation_method="linear",
        nozzle_position=0,
        coordinate_system_orientation="combustion_chamber_to_nozzle")


def foguete(mot, aj):
    r = Rocket(radius=0.1015, mass=aj.massa(18.998),
               inertia=aj.inercia((73.316, 73.316, 0.15982)),
               power_off_drag=aj.arrasto(0.44, "off"), power_on_drag=aj.arrasto(0.44, "on"),
               center_of_mass_without_motor=aj.cg(1.3),
               coordinate_system_orientation="nose_to_tail")
    r.set_rail_buttons(1.5, 2, 45)
    r.add_motor(motor=mot, position=3.391)
    r.add_nose(length=0.610, kind="tangent", position=0)
    aj.aletas(r, n=4, span=0.165, root_chord=0.152, tip_chord=0.0762,
              sweep_length=float(np.tan(np.radians(13)) * 0.165), position=3.050,
              radius=0.0775)
    r.add_tail(top_radius=0.1015, bottom_radius=0.0775, length=0.127, position=1.2)
    r.add_parachute("Drogue", cd_s=1.5 * np.pi * (24 * 25.4 / 1000) * (24 * 25.4 / 1000) / 4,
                    trigger="apogee", sampling_rate=105, lag=1, noise=(0, 8.3, 0.5))
    r.add_parachute("Main", cd_s=2.2 * np.pi * (120 * 25.4 / 1000) * (120 * 25.4 / 1000) / 4,
                    trigger=167.64, sampling_rate=105, lag=1, noise=(0, 8.3, 0.5))
    return r
