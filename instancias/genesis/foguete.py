"""GENESIS — Faraday Rocketry UPV — EuRoC'23.

Cópia fiel de docs/examples/genesis_flight_sim.ipynb (RocketPy v1.14.0). Os valores do
foguete passam pelo objeto ``aj`` (sim/nucleo.py), que devolve o original ou o ajustado.
"""
from pathlib import Path

from rocketpy import Environment, Rocket
from rocketpy.motors import SolidMotor

D = Path(__file__).resolve().parent
COMUM = D.parent / "_comum"

VOO = dict(inclination=84, heading=133, rail_length=12)


def ambiente():
    env = Environment(gravity=9.80665, date=(2023, 10, 12, 14), latitude=39.38895,
                      longitude=-8.28837, elevation=160, datum="WGS84", timezone="Portugal")
    env.set_atmospheric_model(type="Reanalysis",
                              file=str(COMUM / "clima/euroc_2023_all_windows.nc"),
                              dictionary="ECMWF")
    env.max_expected_height = 4000
    return env


def motor():
    return SolidMotor(
        thrust_source=str(COMUM / "motores/Cesaroni_3618L995-P.eng"),
        burn_time=3.8, grain_number=3, grain_density=1815,
        grain_initial_inner_radius=0.015, grain_outer_radius=0.033,
        grain_initial_height=0.12, nozzle_radius=0.042354, throat_radius=0.00925,
        grain_separation=0.005, grains_center_of_mass_position=0.243,
        dry_inertia=(0, 0, 0), center_of_dry_mass_position=0.895, dry_mass=0)


def foguete(mot, aj):
    r = Rocket(radius=0.047, mass=aj.massa(9.214),
               inertia=aj.inercia((7.5046, 7.5046, 0.042241)),
               center_of_mass_without_motor=aj.cg(0.895),
               power_off_drag=aj.arrasto(str(D / "dados/drag_coefficient_power_off.csv"), "off"),
               power_on_drag=aj.arrasto(str(D / "dados/drag_coefficient_power_on.csv"), "on"),
               coordinate_system_orientation="tail_to_nose")
    r.set_rail_buttons(0.98, 0.095)
    r.add_motor(mot, position=0.0)
    r.add_nose(length=0.27, kind="vonKarman", position=2.372)
    aj.aletas(r, n=4, span=0.105, root_chord=0.2, tip_chord=0.11, position=0.25)
    r.add_parachute(name="Drogue", cd_s=0.285005285533666, trigger="apogee",
                    sampling_rate=105, lag=1, noise=(0, 8.3, 0.5))
    r.add_parachute(name="Main", cd_s=1.1, trigger=870, sampling_rate=105, lag=1,
                    noise=(0, 8.3, 0.5))
    return r
