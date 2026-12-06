"""Erebus-11 — BME Suborbitals — EuRoC'22.

Cópia fiel de docs/examples/erebus_flight_sim.ipynb (RocketPy v1.14.0).
"""
from pathlib import Path

from rocketpy import Environment, Rocket, SolidMotor

D = Path(__file__).resolve().parent
COMUM = D.parent / "_comum"

VOO = dict(inclination=84, heading=133, rail_length=12)


def ambiente():
    env = Environment(gravity=9.80665, date=(2022, 10, 15, 16), latitude=39.3897,
                      longitude=-8.2889639, elevation=160, datum="WGS84",
                      timezone="Portugal")
    env.set_atmospheric_model(type="Reanalysis",
                              file=str(COMUM / "clima/euroc_2022_all_windows.nc"),
                              dictionary="ECMWF")
    env.max_expected_height = 4000
    return env


def motor():
    return SolidMotor(
        dry_mass=0, thrust_source=str(D / "dados/thrust_source.csv"), burn_time=3.657,
        grain_number=1, grain_density=1196.6353410211093,
        grain_initial_inner_radius=0.0135, grain_outer_radius=0.027,
        grain_initial_height=0.572, grain_separation=0,
        grains_center_of_mass_position=0.3, dry_inertia=(0, 0, 0),
        center_of_dry_mass_position=0, nozzle_radius=0.02025, nozzle_position=0,
        throat_radius=0.0135,
        coordinate_system_orientation="nozzle_to_combustion_chamber")


def foguete(mot, aj):
    r = Rocket(radius=0.04575, mass=aj.massa(5.82),
               inertia=aj.inercia((2.571, 2.571, 0.0056233)),
               center_of_mass_without_motor=aj.cg(1.192),
               power_off_drag=aj.arrasto(str(D / "dados/drag_curve.csv"), "off"),
               power_on_drag=aj.arrasto(str(D / "dados/drag_curve.csv"), "on"),
               coordinate_system_orientation="tail_to_nose")
    r.set_rail_buttons(1.392, 0.692)
    r.add_motor(mot, position=0.211668)
    r.add_nose(length=0.391113, kind="vonKarman", position=2.3841)
    aj.aletas(r, n=4, span=0.08, root_chord=0.12, tip_chord=0.05, position=0.395787)
    r.add_tail(bottom_radius=0.03575, length=0.079119, position=0.290787,
               top_radius=0.04575)
    return r
