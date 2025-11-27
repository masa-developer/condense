# -*- coding: utf-8 -*-
"""
Created on Fri Nov 21 14:13:56 2025

@author: VK
"""
import math
import numpy as np
import matplotlib.pyplot as plt

# ---------------------------
# Psychrometric functions
# ---------------------------

def sat_pressure(T):
    """Saturation vapor pressure (kPa) using Tetens formula."""
    return 0.61078 * math.exp((17.27 * T) / (T + 237.3))

def humidity_ratio(Pw, P=101.3):
    """Humidity ratio W (kg/kg dry air)."""
    return 0.622 * Pw / (P - Pw)

def vapor_concentration(W, rho_air=1.23):
    """Convert humidity ratio to vapor concentration (kg/m³)."""
    Yv = W / (1 + W)
    return rho_air * Yv

def dew_point(T, RH):
    """Dew point using Magnus formula."""
    a = 17.27
    b = 237.7
    alpha = ((a * T) / (b + T)) + math.log(RH)
    return (b * alpha) / (a - alpha)


# ---------------------------
# Input conditions
# ---------------------------
T_air = 25.0        # °C
RH = 0.75           # 75%
v_air = 5.0         # m/s
P = 101.3           # kPa
L = 1.0             # characteristic length (m)

# Air properties
rho_air = 1.23
mu_air = 1.75e-5
D_v = 2.5e-5        # diffusivity of water vapor


# ---------------------------
# Air vapor state
# ---------------------------
Pws_air = sat_pressure(T_air)
Pw_air = RH * Pws_air
W1 = humidity_ratio(Pw_air, P)
Cv1 = vapor_concentration(W1)

# Mass transfer coefficient
Sc = mu_air / (rho_air * D_v)
Re = rho_air * v_air * L / mu_air
Sh = 0.664 * (Re ** 0.5) * (Sc ** (1/3))
hm = Sh * D_v / L    # m/s

# Dew point temperature
T_dew = dew_point(T_air, RH)


# ---------------------------
# Sweep surface temperatures
# ---------------------------
temps = np.linspace(-10, 20, 61)  # °C
cond_rate = []

for Ts in temps:
    Pws_s = sat_pressure(Ts)
    W2 = humidity_ratio(Pws_s, P)
    Cv2 = vapor_concentration(W2)
    m_dot = hm * max(0, Cv1 - Cv2)  # no negative condensation
    cond_rate.append(m_dot * 3600 * 1000)  # g/m²·h


# ---------------------------
# Plot results
# ---------------------------
plt.figure(figsize=(8, 5))
plt.plot(temps, cond_rate, label="Condensation Rate")

# Dew point line
plt.axvline(T_dew, linestyle="--", color="red",
            label=f"Dew Point = {T_dew:.2f}°C")

plt.xlabel("Surface Temperature (°C)")
plt.ylabel("Condensation Rate (g/m²·h)")
plt.title("Condensation vs Surface Temperature\nAir 25°C, 75% RH, 1 m/s")
plt.grid(True)
plt.legend()
plt.show()
