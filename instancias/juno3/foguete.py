"""Juno III — Projeto Jupiter (USP) — Spaceport America Cup 2023.

Cópia fiel de docs/examples/juno3_flight_sim.ipynb (RocketPy v1.14.0). A curva de arrasto
vem do RASAero II. O exemplo reescala ``juno.power_off_drag`` e ``power_on_drag`` por
``0.38 / Cd(0.6)`` (análise CFD) depois de montar o foguete; no RocketPy v1.14.0 essas
atribuições não chegam ao voo (o Flight lê ``power_*_drag_7d``), e aqui o voo usa a curva
do CSV sem a escala, como o exemplo executado nessa versão.
"""
from pathlib import Path

from rocketpy import Environment, Function, Rocket, SolidMotor

D = Path(__file__).resolve().parent
COMUM = D.parent / "_comum"

VOO = dict(inclination=85, heading=105, rtol=1e-6, atol=1e-6, max_time=600,
           rail_length=5.2)


def ambiente():
    env = Environment(latitude=32.939377, longitude=-106.911986, elevation=1480)
    env.set_date(date=(2023, 6, 23, 17), timezone="America/Denver")
    env.set_atmospheric_model(
        type="Reanalysis",
        file=str(COMUM / "clima/spaceport_america_pressure_levels_2023_hourly.nc"),
        dictionary="ECMWF")
    env.max_expected_height = 6000
    return env


def motor():
    return SolidMotor(
        thrust_source=str(D / "dados/mandioca_thrust_curve.csv"),
        reshape_thrust_curve=(5.8, 8800), grain_number=5, grain_separation=0.006,
        grain_outer_radius=0.0465, grain_initial_inner_radius=0.016,
        grain_initial_height=0.156, grain_density=1748.9, nozzle_radius=0.0335,
        throat_radius=0.0114, interpolation_method="linear", dry_mass=0.00000000001,
        grains_center_of_mass_position=-0.683, center_of_dry_mass_position=-0.683,
        dry_inertia=(0.0000000000001, 0.0000000000001, 0.0000000000001),
        nozzle_position=-1.294)


def foguete(mot, aj):
    curva = str(D / "dados/drag_curve.csv")
    r = Rocket(radius=0.0655, mass=aj.massa(24.05), inertia=aj.inercia((15.07, 15.07, 0.067)),
               power_off_drag=aj.arrasto(curva, "off"), power_on_drag=aj.arrasto(curva, "on"),
               center_of_mass_without_motor=aj.cg(0),
               coordinate_system_orientation="tail_to_nose")
    r.add_motor(mot, 0)
    r.add_nose(length=0.565, kind="vonKarman", position=1.477)
    aj.aletas(r, n=4, root_chord=0.20, tip_chord=0.12, span=0.130, position=-0.928,
              cant_angle=0,
              airfoil=(Function([[0, 0.0002], [2, 0.3320], [4, 0.6335], [6, 0.6877]]),
                       "degrees"))
    r.add_tail(top_radius=0.0655, bottom_radius=0.0535, length=0.068, position=-1.226)
    r.set_rail_buttons(upper_button_position=0.24, lower_button_position=-1.17,
                       angular_position=45)
    r.add_parachute("Drogue", cd_s=0.885, trigger="apogee", sampling_rate=105,
                    noise=(0, 8.3, 0.5), lag=0.5)
    return r
