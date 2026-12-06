"""Halcyon — Aerospace Team Graz — EuRoC'23.

Cópia fiel de docs/examples/halcyon_flight_sim.ipynb (RocketPy v1.14.0), usando a
reanálise local (``env``) do voo. O ambiente de previsão com atmosfera personalizada que
o exemplo cria antes (``Env``) é descartado por ele mesmo e não entra no voo.

Única diferença em relação ao notebook: o .eng do Halcyon começa em t = 0,0 s e o
``Motor.import_eng`` do RocketPy v1.14.0 acrescenta um ponto (0, 0) na frente, o que gera
dois pontos em t = 0, impulso total NaN e uma simulação que não termina. A curva de empuxo
é a mesma do arquivo (sem alterá-lo), só sem esse ponto duplicado (impulso total de
9.755,85 N·s, igual aos 9.755,8 N·s do exemplo publicado).
"""
from pathlib import Path

from rocketpy import Environment, Motor, Rocket
from rocketpy.motors import CylindricalTank, Fluid, HybridMotor
from rocketpy.motors.tank import MassFlowRateBasedTank

D = Path(__file__).resolve().parent
COMUM = D.parent / "_comum"

VOO = dict(inclination=85, heading=90, rail_length=12)


def ambiente():
    env = Environment(gravity=9.80665, date=(2023, 10, 13, 14), latitude=39.388692,
                      longitude=-8.287814, elevation=130, datum="WGS84",
                      timezone="Portugal")
    env.set_atmospheric_model(type="Reanalysis",
                              file=str(COMUM / "clima/euroc_2023_all_windows.nc"),
                              dictionary="ECMWF")
    env.max_expected_height = 4000
    return env


def _empuxo():
    pontos = Motor.import_eng(str(D / "dados/engine_Halcyon_4thHotfire.eng"))[2]
    return pontos[1:] if pontos[1][0] == 0 else pontos


def motor():
    oxidizer_liq = Fluid(name="N2O_l", density=960)
    oxidizer_gas = Fluid(name="N2O_g", density=1.9277)
    tank_shape = CylindricalTank(70 / 1000, 320 / 1000)
    oxidizer_tank = MassFlowRateBasedTank(
        name="oxidizer_tank", geometry=tank_shape, flux_time=(5), initial_liquid_mass=4.2,
        initial_gas_mass=0, liquid_mass_flow_rate_in=0, liquid_mass_flow_rate_out=4.2 / 5,
        gas_mass_flow_rate_in=0, gas_mass_flow_rate_out=0, liquid=oxidizer_liq,
        gas=oxidizer_gas)
    hybrid_motor = HybridMotor(
        thrust_source=_empuxo(),
        dry_mass=10670 / 1000, dry_inertia=(1.668, 1.668, 0.026),
        center_of_dry_mass_position=780 / 1000, burn_time=5, reshape_thrust_curve=False,
        grain_number=1, grain_separation=0, grain_outer_radius=43 / 1000,
        grain_initial_inner_radius=22.5 / 1000, grain_initial_height=310 / 1000,
        grain_density=920, nozzle_radius=0.0141, throat_radius=0.00677,
        interpolation_method="linear", grains_center_of_mass_position=385 / 1000,
        coordinate_system_orientation="nozzle_to_combustion_chamber")
    hybrid_motor.add_tank(tank=oxidizer_tank, position=934.75 / 1000)
    return hybrid_motor


def foguete(mot, aj):
    r = Rocket(radius=152.4 / 2000, mass=aj.massa(14613 / 1000),
               inertia=aj.inercia((24.56, 24.56, 70.074)),
               center_of_mass_without_motor=aj.cg(2344 / 1000),
               power_off_drag=aj.arrasto(str(D / "dados/DragCoeffOR_off.csv"), "off"),
               power_on_drag=aj.arrasto(str(D / "dados/DragCoeffOR_on.csv"), "on"),
               coordinate_system_orientation="tail_to_nose")
    r.set_rail_buttons(2.808, 1.549)
    r.add_motor(mot, position=20 / 1000)
    r.add_nose(length=0.46, kind="vonKarman", position=3556 / 1000)
    aj.aletas(r, n=4, span=0.125, root_chord=0.247, tip_chord=0.045, position=0.263)
    r.add_tail(top_radius=152.4 / 2000, bottom_radius=0.0496, length=0.254, position=0.254)
    r.add_parachute(name="Main", cd_s=9.621, trigger="apogee", sampling_rate=100, lag=5)
    return r
