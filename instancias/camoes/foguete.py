"""Camões — Rocket Experiment Division — EuRoC'23.

Cópia fiel de docs/examples/camoes_flight_sim.ipynb (RocketPy v1.14.0), incluindo o air
brake com o controlador do exemplo (que age antes do apogeu). O paraquedas de drogue só
dispara depois do apogeu.
"""
from pathlib import Path

import numpy as np
from rocketpy import Environment, Rocket, SolidMotor

D = Path(__file__).resolve().parent
COMUM = D.parent / "_comum"

VOO = dict(inclination=84, heading=133, rail_length=12)

# Cd do air brake por Mach (chave) para níveis de abertura 0, 0.1, ..., 1.0 (11 valores).
_CD_AIRBRAKE = {
    0.1: [0.7692, 0.7663, 0.7762, 0.7847, 0.7999, 0.8246, 0.8310, 0.8499, 0.8738, 0.8945, 1.1018],
    0.2: [0.7508, 0.7513, 0.7670, 0.7782, 0.7943, 0.8063, 0.8243, 0.8493, 0.8781, 0.8925, 0.9851],
    0.3: [0.7445, 0.7571, 0.7699, 0.7828, 0.7985, 0.8114, 0.8379, 0.8634, 0.8834, 0.8947, 0.9782],
    0.4: [0.7492, 0.7566, 0.7698, 0.7840, 0.7994, 0.8136, 0.8399, 0.8665, 0.8834, 0.8969, 0.9659],
    0.5: [0.7454, 0.7537, 0.7651, 0.7811, 0.7987, 0.8163, 0.8404, 0.8631, 0.8788, 0.8951, 0.9416],
    0.6: [0.7036, 0.7237, 0.7359, 0.7496, 0.7684, 0.7899, 0.8153, 0.8406, 0.8539, 0.8712, 0.9286],
    0.7: [0.6810, 0.6948, 0.7076, 0.7233, 0.7427, 0.7629, 0.7876, 0.8073, 0.8272, 0.8453, 0.8960],
    0.8: [0.6578, 0.6739, 0.6870, 0.7036, 0.7240, 0.7457, 0.7676, 0.7880, 0.8098, 0.8278, 0.8799],
    0.9: [0.6574, 0.6634, 0.6794, 0.6958, 0.7201, 0.7395, 0.7618, 0.7844, 0.8057, 0.8278, 0.8628],
    1.0: [0.8350, 0.8241, 0.8403, 0.8593, 0.8832, 0.9070, 0.9358, 0.9639, 0.9881, 1.0093, 1.0347],
    1.1: [0.8610, 0.8447, 0.8617, 0.8800, 0.9027, 0.9244, 0.9515, 0.9810, 1.0069, 1.0253, 1.0560],
}


def ambiente():
    env = Environment(gravity=9.80665, date=(2023, 10, 14, 14), latitude=39.3900032043457,
                      longitude=-8.2895383834838, elevation=107, datum="WGS84",
                      timezone="Portugal")
    env.set_atmospheric_model(type="Reanalysis",
                              file=str(COMUM / "clima/euroc_2023_all_windows.nc"),
                              dictionary="ECMWF")
    env.max_expected_height = 4000
    return env


def motor():
    return SolidMotor(
        thrust_source=str(D / "dados/thrust_source.csv"), burn_time=3.72, grain_number=6,
        grain_density=1637, grain_initial_inner_radius=0.015, grain_outer_radius=0.045,
        grain_initial_height=0.15, nozzle_radius=0.034, throat_radius=0.0135,
        grain_separation=0.005, grains_center_of_mass_position=-0.7566,
        dry_inertia=(0, 0, 0), center_of_dry_mass_position=0, dry_mass=0,
        nozzle_position=-1.3346)


def drogue_trigger(p, h, y):
    return True if y[5] < 5 and y[2] > 300 else False


def controller_function(time, sampling_rate, state, state_history, observed_variables,
                        air_brakes):
    new_deployment_level = 0

    if time <= 11.4:
        new_deployment_level = 1
    else:
        new_deployment_level = (-0.002906 * np.power(time, 3) + 0.1497 * np.power(time, 2)
                                + -2.563 * time + 14.96)

    if time > 19.6:
        new_deployment_level = 0

    if time < 3.8:
        new_deployment_level = 0

    air_brakes.deployment_level = new_deployment_level

    return time, air_brakes.deployment_level


def foguete(mot, aj):
    r = Rocket(radius=0.0715, mass=aj.massa(22.8), inertia=aj.inercia((16.2, 16.2, 0.066)),
               center_of_mass_without_motor=aj.cg(0),
               power_off_drag=aj.arrasto(str(D / "dados/drag_coefficient_power_off.csv"), "off"),
               power_on_drag=aj.arrasto(str(D / "dados/drag_coefficient_power_on.csv"), "on"),
               coordinate_system_orientation="tail_to_nose")
    r.set_rail_buttons(0.5, 0.2)
    r.add_motor(mot, position=0)
    r.add_nose(length=0.455, kind="vonKarman", position=1.1884)
    aj.aletas(r, n=4, span=0.155, root_chord=0.185, tip_chord=0.15, position=-1.0866)
    r.add_tail(top_radius=0.0715, bottom_radius=0.037, length=0.048, position=-1.2866)
    r.add_parachute("Drogue", cd_s=0.33, sampling_rate=400, lag=1.5, trigger=drogue_trigger)
    curva = [[i / 10, mach, cd] for mach, cds in _CD_AIRBRAKE.items()
             for i, cd in enumerate(cds)]
    r.add_air_brakes(drag_coefficient_curve=curva, controller_function=controller_function,
                     sampling_rate=10, reference_area=None, clamp=True,
                     initial_observed_variables=(0, 0), override_rocket_drag=True,
                     name="Air Brakes")
    return r
