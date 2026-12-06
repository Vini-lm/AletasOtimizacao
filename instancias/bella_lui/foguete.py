"""Bella Lui — EPFL Rocket Team — 2020.

Cópia fiel de docs/examples/bella_lui_flight_sim.ipynb (RocketPy v1.14.0).
"""
from pathlib import Path

import numpy as np
from rocketpy import Environment, Rocket, SolidMotor

D = Path(__file__).resolve().parent

VOO = dict(rail_length=4.2, inclination=89, heading=45)


def ambiente():
    env = Environment(gravity=9.81, latitude=47.213476, longitude=9.003336,
                      date=(2020, 2, 22, 13), elevation=407)
    env.set_atmospheric_model(type="Reanalysis",
                              file=str(D / "dados/bella_lui_weather_data_ERA5.nc"),
                              dictionary="ECMWF")
    env.max_expected_height = 1000
    return env


def motor():
    return SolidMotor(
        thrust_source=str(D / "dados/AeroTech_K828FJ.eng"), burn_time=2.43,
        dry_mass=0.001, dry_inertia=(0, 0, 0), center_of_dry_mass_position=0.3,
        grains_center_of_mass_position=0.3, grain_number=3, grain_separation=3 / 1000,
        grain_density=782.4, grain_outer_radius=85.598 / 2000,
        grain_initial_inner_radius=33.147 / 1000, grain_initial_height=152.4 / 1000,
        nozzle_radius=44.45 / 1000, throat_radius=21.4376 / 1000,
        interpolation_method="linear", nozzle_position=0,
        coordinate_system_orientation="nozzle_to_combustion_chamber")


def foguete(mot, aj):
    r = Rocket(radius=156 / 2000, mass=aj.massa(18.227 - 0.001),
               inertia=aj.inercia((0.78267, 0.78267, 0.064244)),
               power_off_drag=aj.arrasto(0.43, "off"), power_on_drag=aj.arrasto(0.43, "on"),
               center_of_mass_without_motor=aj.cg(0))
    r.set_rail_buttons(0.1, -0.5)
    r.add_motor(motor=mot, position=-1.1356)
    r.add_nose(length=0.242, kind="tangent", position=1.3 + 0.242)
    aj.aletas(r, n=3, span=0.200, root_chord=0.280, tip_chord=0.125, position=-0.75)
    r.add_tail(top_radius=156 / 2000, bottom_radius=135 / 2000, length=0.050,
               position=-1.0856)
    r.add_parachute("Drogue", cd_s=np.pi / 4, trigger="apogee",
                    sampling_rate=105, lag=1, noise=(0, 8.3, 0.5))
    return r
