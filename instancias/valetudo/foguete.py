"""Valetudo — Projeto Jupiter (USP) — LASC 2019.

Cópia fiel de docs/examples/valetudo_flight_sim.ipynb (RocketPy v1.14.0). O exemplo deixa
a reanálise comentada, então o voo usa a atmosfera padrão (ISA) sem vento.
"""
from pathlib import Path

from rocketpy import Environment, Rocket, SolidMotor

D = Path(__file__).resolve().parent

VOO = dict(rail_length=5.7, inclination=84.7, heading=53)


def ambiente():
    return Environment(date=(2019, 8, 10, 21), latitude=-23.363611,
                       longitude=-48.011389, elevation=668)


def motor():
    return SolidMotor(
        thrust_source=str(D / "dados/keron_thrust_curve.csv"), burn_time=5.274,
        dry_mass=0.001, dry_inertia=(0, 0, 0), center_of_dry_mass_position=0.42,
        grains_center_of_mass_position=0.42, grain_number=6, grain_separation=6 / 1000,
        grain_density=1707, grain_outer_radius=21.4 / 1000,
        grain_initial_inner_radius=9.65 / 1000, grain_initial_height=120 / 1000,
        nozzle_radius=21.642 / 1000, throat_radius=8 / 1000,
        interpolation_method="linear", nozzle_position=0,
        coordinate_system_orientation="nozzle_to_combustion_chamber")


def foguete(mot, aj):
    r = Rocket(radius=40.45 / 1000, mass=aj.massa(8.257),
               inertia=aj.inercia((3.675, 3.675, 0.007)),
               power_off_drag=aj.arrasto(str(D / "dados/Cd_PowerOff_RASAero.csv"), "off"),
               power_on_drag=aj.arrasto(str(D / "dados/Cd_PowerOn_RASAero.csv"), "on"),
               center_of_mass_without_motor=aj.cg(0))
    r.set_rail_buttons(0.224, -0.93, 30)
    r.add_motor(motor=mot, position=-1.024)
    r.add_nose(length=0.274, kind="tangent", position=1.134)
    aj.aletas(r, n=3, span=0.077, root_chord=0.058, tip_chord=0.018, position=-0.906)
    r.add_parachute("Drogue", cd_s=0.349 * 1.3, trigger="apogee", sampling_rate=105,
                    lag=1, noise=(0, 8.3, 0.5))
    return r
