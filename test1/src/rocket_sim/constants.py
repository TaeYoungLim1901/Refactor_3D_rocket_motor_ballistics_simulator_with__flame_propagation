"""KNSB propellant constants and unit-conversion factors.

See docs/assumptions.md for the sourcing/rationale behind the values marked
"literature-sourced" below (not given by the original project spec).
"""

# --- Spec-given KNSB (65/35) constants ---
KNSB_RHO_P = 1841.0          # propellant density, kg/m^3
KNSB_A_MM_S_MPA = 5.13       # burn rate coefficient, mm/s per MPa^n
KNSB_N = 0.32                # burn rate pressure exponent
KNSB_CSTAR = 870.0           # characteristic velocity, m/s (delivered; kept for
                             # reference -- ballistics now models c* as
                             # KNSB_CSTAR_EFF * c_star_ideal(gamma, R, T0))
KNSB_CSTAR_EFF = 0.976       # eta_c* = 870 / 891.2 = c*_delivered / c*_ideal
                             # (c*_ideal at gamma=1.13, R=200 J/kgK, T0=1600 K)

# --- Literature-sourced constants (not in the original spec; see docs/assumptions.md) ---
T0_CHAMBER = 1600.0          # combustion chamber temperature, K
R_GAS = 200.0                # specific gas constant of combustion products, J/(kg*K)
GAMMA = 1.13                 # ratio of specific heats of combustion products

# --- Environment defaults ---
P_AMBIENT = 101325.0         # ambient pressure, Pa (sea level)
G0 = 9.80665                 # standard gravity, m/s^2

# --- Flame-spread velocity (not given in the original spec) ---
# The rate at which ignition propagates across the burning surface once
# started from a single axial seed location (see rocket_sim/ignition.py).
# Reported convective flame-spread rates for small solid motors span roughly
# tens of mm/s to a few m/s depending on igniter energy/pressurization rate;
# chosen here in the middle of that range and, deliberately, slow enough
# that the spread is visually observable over a multi-second GUI run rather
# than completing within the first rendered frame -- this simulator exists
# specifically to let a user *watch* the propagation, so "visually legible
# in the GUI" is a real design constraint here alongside physical plausibility.
V_FLAME_SPREAD = 0.15  # m/s

# --- Ignition bootstrap ---
# The Saint-Robert burn rate law r = a*Pc^n gives r=0 at Pc=0, which is a
# degenerate fixed point for the dynamic chamber ODE (no igniter -> never
# ignites). A nominal small igniter seed pressure is used as the initial
# condition to kick off the feedback loop; its exact value only affects the
# very start of the transient, not the sustained burn.
IGNITION_PC = 0.5e6          # Pa

# --- Erosive burning (Lenoir-Robillard correlation), not given in the
# original spec (which specifies no axial/erosive burning behavior at all) ---
# r = r0(Pc) + LR_ALPHA * G^0.8 / L_char^0.2 * exp(-LR_BETA * rho_p * r0 / G)
# (G: local mass flux kg/(m^2 s), L_char: local hydraulic diameter m, all SI).
# The original Lenoir & Robillard (1957) correlation's alpha/beta are
# empirical, propellant- and motor-specific fit constants -- there is no
# universal SI value, and none is calibrated for KNSB in the original spec.
# These are chosen (not sourced from a specific calibration) to produce a
# visible-but-bounded erosive-rate augmentation (order tens-of-percent local
# rate increase at the highest mass-flux stations of a representative small
# BATES motor run), verified empirically against this project's own
# simulation output rather than against experimental erosive-burning data.
LR_ALPHA = 1.0e-5
LR_BETA = 1.0

# --- Unit-conversion factors ---
PA_PER_MPA = 1.0e6
M_PER_MM = 1.0e-3
