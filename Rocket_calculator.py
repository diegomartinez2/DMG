#!/usr/bin/env python
# -*- coding: utf-8 -*-
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider
import numpy as np

G0 = 9.80665  # Aceleración estándar de la gravedad (m/s^2)


def delta_v(m_initial: np.ndarray, m_final: float, v_exhaust: float) -> np.ndarray:
    """Calcula Delta-v mediante la ecuación ideal del cohete de Tsiolkovski."""
    ratio = np.maximum(m_initial / m_final, 1.0)
    return v_exhaust * np.log(ratio)


def main() -> None:
    m_final_init = 1000.0   # Masa seca / final inicial (kg)
    m0_max_init = 20000.0   # Masa inicial máxima (kg)
    ve_values = [2500.0, 3500.0, 4400.0]  # Velocidades de escape (m/s)

    fig, ax = plt.subplots(figsize=(9, 5.5))
    plt.subplots_adjust(bottom=0.25)

    m0 = np.linspace(m_final_init, m0_max_init, 300)
    lines = []
    for ve in ve_values:
        dv = delta_v(m0, m_final_init, ve)
        isp = ve / G0
        (line,) = ax.plot(m0, dv, lw=2, label=f"v_e = {ve:.0f} m/s (Isp ≈ {isp:.0f} s)")
        lines.append((line, ve))

    ax.set_title("Ecuación de Tsiolkovski: Δv frente a Masa Inicial (m₀)")
    ax.set_xlabel("Masa inicial m₀ (kg)")
    ax.set_ylabel("Δv (m/s)")
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(loc="lower right")

    ax_mf = plt.axes([0.18, 0.12, 0.65, 0.03])
    ax_m0max = plt.axes([0.18, 0.06, 0.65, 0.03])

    slider_mf = Slider(
        ax_mf, "Masa seca m_f (kg)", 200.0, 5000.0, valinit=m_final_init, valstep=50.0
    )
    slider_m0max = Slider(
        ax_m0max, "m₀ máx (kg)", 5000.0, 100000.0, valinit=m0_max_init, valstep=500.0
    )

    def update(_val: float) -> None:
        mf = slider_mf.val
        m0_top = max(slider_m0max.val, mf + 100.0)
        x_vals = np.linspace(mf, m0_top, 300)
        for line_obj, ve in lines:
            line_obj.set_xdata(x_vals)
            line_obj.set_ydata(delta_v(x_vals, mf, ve))
        ax.relim()
        ax.autoscale_view()
        fig.canvas.draw_idle()

    slider_mf.on_changed(update)
    slider_m0max.on_changed(update)

    plt.show()


if __name__ == "__main__":
    main()
