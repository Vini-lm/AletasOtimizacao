"""Astra — Faraday Rocketry UPV — EuRoC'22.

Cópia fiel de docs/examples/astra_flight_sim.ipynb (RocketPy v1.14.0).
"""
from pathlib import Path

from rocketpy import Environment, Rocket, SolidMotor

D = Path(__file__).resolve().parent
COMUM = D.parent / "_comum"

VOO = dict(inclination=84, heading=133, rail_length=12)


def ambiente():
    env = Environment(gravity=9.80665, date=(2022, 10, 13, 16), latitude=39.3897,
                      longitude=-8.2889639, elevation=160, datum="WGS84",
                      timezone="Portugal")
    env.set_atmospheric_model(type="Reanalysis",
                              file=str(COMUM / "clima/euroc_2022_all_windows.nc"),
                              dictionary="ECMWF")
    env.max_expected_height = 4000
    return env


def motor():
    return SolidMotor(
        thrust_source=str(D / "dados/Cesaroni_4263L1350-P.eng"), burn_time=3.284,
        grain_number=1, grain_density=1256.7753406541794,
        grain_initial_inner_radius=0.01875, grain_outer_radius=0.0375,
        grain_initial_height=0.486, nozzle_radius=0.028125, nozzle_position=0,
        throat_radius=0.01875, grain_separation=0, grains_center_of_mass_position=0.243,
        dry_inertia=(0, 0, 0), center_of_dry_mass_position=0, dry_mass=0)


def foguete(mot, aj):
    r = Rocket(radius=0.047, mass=aj.massa(10.6462),
               inertia=aj.inercia((6.6986, 6.6986, 0.040824)),
               center_of_mass_without_motor=aj.cg(1.3957),
               power_off_drag=aj.arrasto(str(D / "dados/drag_coefficient.csv"), "off"),
               power_on_drag=aj.arrasto(str(D / "dados/drag_coefficient.csv"), "on"),
               coordinate_system_orientation="tail_to_nose")
    r.set_rail_buttons(1.5957, 1.1957)
    r.add_motor(mot, position=0.7146163949)
    r.add_nose(length=0.27, kind="vonKarman", position=2.5214)
    aj.aletas(r, n=4, span=0.117, root_chord=0.2, tip_chord=0.118, position=0.9134)
    return r
