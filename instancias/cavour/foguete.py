"""Cavour — PoliTo Rocket Team — EuRoC'23.

Cópia fiel de docs/examples/cavour_flight_sim.ipynb (RocketPy v1.14.0). A curva de arrasto
vem do RASAero II.
"""
from pathlib import Path

from rocketpy import Environment, Rocket, SolidMotor

D = Path(__file__).resolve().parent
COMUM = D.parent / "_comum"

VOO = dict(inclination=84, heading=133, rail_length=12)


def ambiente():
    env = Environment(gravity=9.80665, date=(2023, 10, 13, 13), latitude=39.388692,
                      longitude=-8.287814, elevation=150, datum="WGS84",
                      timezone="Portugal")
    env.set_atmospheric_model(type="Reanalysis",
                              file=str(COMUM / "clima/euroc_2023_all_windows.nc"),
                              dictionary="ECMWF")
    env.max_expected_height = 4000
    return env


def motor():
    return SolidMotor(
        thrust_source=str(COMUM / "motores/Cesaroni_3618L995-P.eng"), burn_time=3.8,
        grain_number=3, grain_density=1653.53, grain_initial_inner_radius=0.011375,
        grain_outer_radius=0.0325, grain_initial_height=0.13244, nozzle_radius=0.0335,
        throat_radius=0.0114, grain_separation=0.001,
        grains_center_of_mass_position=0.19966000000000006, dry_inertia=(0, 0, 0),
        center_of_dry_mass_position=1.1994, dry_mass=0)


def foguete(mot, aj):
    r = Rocket(radius=0.052, mass=aj.massa(8.219),
               inertia=aj.inercia((4.449, 4.449, 0.014634)),
               center_of_mass_without_motor=aj.cg(1.1994),
               power_off_drag=aj.arrasto(str(D / "dados/drag_coefficient_power_off.csv"), "off"),
               power_on_drag=aj.arrasto(str(D / "dados/drag_coefficient_power_on.csv"), "on"),
               coordinate_system_orientation="tail_to_nose")
    r.set_rail_buttons(1.0954, 0.005400000000000071)
    r.add_motor(mot, position=0)
    r.add_nose(length=0.52, kind="vonKarman", position=2.7224)
    aj.aletas(r, n=4, span=0.1, root_chord=0.2, tip_chord=0.07, position=0.2104)
    return r
