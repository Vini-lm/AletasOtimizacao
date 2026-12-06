"""Defiance Mk. IV — University of Toronto Aerospace Team — Launch Canada 2024.

Cópia fiel de docs/examples/defiance_flight_sim.ipynb (RocketPy v1.14.0). Atmosfera
personalizada (ISA com vento constante), sem reanálise.
"""
import datetime
from pathlib import Path

from rocketpy import Environment, Rocket
from rocketpy.motors import CylindricalTank, Fluid, HybridMotor
from rocketpy.motors.tank import MassFlowRateBasedTank

D = Path(__file__).resolve().parent

VOO = dict(inclination=85, heading=90, rail_length=10)


def ambiente():
    flight_date = datetime.date(2024, 8, 24)
    env = Environment(latitude=47.966527, longitude=-81.87413, elevation=1383.4)
    env.set_date((flight_date.year, flight_date.month, flight_date.day, 0))
    env.set_atmospheric_model(type="custom_atmosphere", wind_v=1.0, wind_u=-2.9)
    return env


def motor():
    oxidizer_liq = Fluid(name="N2O_l", density=960)
    oxidizer_gas = Fluid(name="N2O_g", density=1.9277)
    tank_shape = CylindricalTank(0.0665, 1.79)
    oxidizer_tank = MassFlowRateBasedTank(
        name="oxidizer_tank", geometry=tank_shape, flux_time=(6.5), liquid=oxidizer_liq,
        gas=oxidizer_gas, initial_liquid_mass=17, initial_gas_mass=0,
        liquid_mass_flow_rate_in=0, liquid_mass_flow_rate_out=17 / 6.5,
        gas_mass_flow_rate_in=0, gas_mass_flow_rate_out=0)
    hybrid_motor = HybridMotor(
        thrust_source=str(D / "dados/Thrust_curve.csv"), dry_mass=13.832,
        dry_inertia=(1.801, 1.801, 0.0305), center_of_dry_mass_position=780 / 1000,
        reshape_thrust_curve=False, grain_number=1, grain_separation=0,
        grain_outer_radius=0.0665, grain_initial_inner_radius=0.061,
        grain_initial_height=1.25, grain_density=920, nozzle_radius=0.0447,
        throat_radius=0.0234, interpolation_method="linear",
        grains_center_of_mass_position=0.377,
        coordinate_system_orientation="nozzle_to_combustion_chamber")
    hybrid_motor.add_tank(tank=oxidizer_tank, position=2.2)
    return hybrid_motor


def foguete(mot, aj):
    r = Rocket(radius=0.07, mass=aj.massa(37.211), inertia=aj.inercia((94.14, 94.14, 0.09)),
               center_of_mass_without_motor=aj.cg(3.29),
               power_off_drag=aj.arrasto(str(D / "dados/DragCurve.csv"), "off"),
               power_on_drag=aj.arrasto(str(D / "dados/DragCurve.csv"), "on"),
               coordinate_system_orientation="tail_to_nose")
    r.add_motor(mot, position=0.2)
    r.add_nose(length=0.563, kind="vonKarman", position=4.947)
    aj.aletas(r, n=3, span=0.115, root_chord=0.4, tip_chord=0.2, position=0.175)
    r.add_tail(top_radius=0.07, bottom_radius=0.064, length=0.0597, position=0.1)
    r.add_parachute(name="main", cd_s=2.2, trigger=305, sampling_rate=100, lag=0)
    r.add_parachute(name="drogue", cd_s=1.55, trigger="apogee", sampling_rate=100, lag=0)
    return r
