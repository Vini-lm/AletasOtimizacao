"""Lince — STAR UC3M — EuRoC'23.

Cópia fiel de docs/examples/lince_flight_sim.ipynb (RocketPy v1.14.0), configuração antes
da abertura do paraquedas (LincePreDeploy), que é a que voa até o apogeu.
"""
from pathlib import Path

from rocketpy import Environment, Rocket, SolidMotor

D = Path(__file__).resolve().parent
COMUM = D.parent / "_comum"

VOO = dict(inclination=84, heading=133, rail_length=12, max_time=399.35159)


def ambiente():
    env = Environment(date=(2023, 10, 12, 11), latitude=39.3897, longitude=-8.288964,
                      elevation=158, datum="WGS84", timezone="Portugal")
    env.set_atmospheric_model(type="Reanalysis",
                              file=str(COMUM / "clima/euroc_2023_all_windows.nc"),
                              dictionary="ECMWF")
    env.max_expected_height = 4000
    return env


def motor():
    return SolidMotor(
        thrust_source=str(COMUM / "motores/Cesaroni_M1101.eng"),
        burn_time=4.736, grain_number=4, grain_density=1363,
        grain_initial_inner_radius=0.01, grain_outer_radius=0.035,
        grain_initial_height=0.16, nozzle_radius=0.0335, nozzle_position=0,
        throat_radius=0.0114, grain_separation=0.00,
        grains_center_of_mass_position=0.315533, dry_inertia=(0, 0, 0),
        center_of_dry_mass_position=1.061, dry_mass=0)


def foguete(mot, aj):
    r = Rocket(radius=0.052, mass=aj.massa(10.6851352),
               inertia=aj.inercia((4.9939475, 4.9939475, 0.0213204)),
               center_of_mass_without_motor=aj.cg(1.061),
               power_off_drag=aj.arrasto(str(D / "dados/drag_coefficient_power_off.csv"), "off"),
               power_on_drag=aj.arrasto(str(D / "dados/drag_coefficient_power_on.csv"), "on"),
               coordinate_system_orientation="tail_to_nose")
    r.add_motor(mot, position=0)
    r.set_rail_buttons(1.54049, 0.13549)
    r.add_nose(length=0.28, kind="vonKarman", position=2.109417)
    aj.aletas(r, n=4, span=0.0825, root_chord=0.17, tip_chord=0.0425, position=0.17)
    r.add_tail(top_radius=0.052, bottom_radius=0.04852, length=0.022, position=0)
    r.add_parachute("Main", cd_s=3.9, trigger="apogee", sampling_rate=150, lag=0,
                    noise=(0, 0, 0))
    return r
