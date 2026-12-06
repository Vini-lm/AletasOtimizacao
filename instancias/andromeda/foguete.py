"""Andromeda — Aristotle Space & Aeronautics Team — EuRoC'22.

Cópia fiel de docs/examples/andromeda_flight_sim.ipynb (RocketPy v1.14.0).
"""
from pathlib import Path

from rocketpy import Environment, Rocket, SolidMotor

D = Path(__file__).resolve().parent
COMUM = D.parent / "_comum"

VOO = dict(inclination=84, heading=133, rail_length=12)


def ambiente():
    env = Environment(gravity=9.80665, date=(2022, 10, 14, 14), latitude=39.388692,
                      longitude=-8.287814, elevation=160, datum="WGS84",
                      timezone="Portugal")
    env.set_atmospheric_model(type="Reanalysis",
                              file=str(COMUM / "clima/euroc_2022_all_windows.nc"),
                              dictionary="ECMWF")
    env.max_expected_height = 4000
    return env


def motor():
    return SolidMotor(
        thrust_source=str(D / "dados/thrust_curve.csv"), burn_time=3.76, grain_number=1,
        grain_density=1468.9079097925262, grain_initial_inner_radius=0.01875,
        grain_outer_radius=0.0375, grain_initial_height=0.893, nozzle_radius=0.028125,
        nozzle_position=0, throat_radius=0.01875, grain_separation=0,
        grains_center_of_mass_position=0.5613903872259161, dry_inertia=(0, 0, 0),
        center_of_dry_mass_position=0.5, dry_mass=0)


def foguete(mot, aj):
    r = Rocket(radius=0.07535, mass=aj.massa(20.9767),
               inertia=aj.inercia((11.249, 11.249, 0.12377)),
               center_of_mass_without_motor=aj.cg(1.3998),
               power_off_drag=aj.arrasto(str(D / "dados/drag_coefficient.csv"), "off"),
               power_on_drag=aj.arrasto(str(D / "dados/drag_coefficient.csv"), "on"),
               coordinate_system_orientation="tail_to_nose")
    r.set_rail_buttons(1.5998, 0.8998)
    r.add_motor(mot, position=0)
    r.add_nose(length=0.3, kind="vonKarman", position=2.4996)
    aj.aletas(r, n=3, span=0.185, root_chord=0.23, tip_chord=0.11, position=0.3546)
    r.add_parachute("Drogue", cd_s=0.84665922014, trigger="apogee", sampling_rate=100,
                    lag=0)
    r.add_parachute("Main", cd_s=8.362919643856031, trigger=500, sampling_rate=100, lag=0)
    return r
