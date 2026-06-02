import streamlit as st
import numpy as np
import plotly.graph_objects as go

# ==================================================
# PAGE
# ==================================================

st.set_page_config(
    page_title="PR Jet Stability Simulator",
    layout="wide"
)

st.title("Photoresist Dispensing Jet Simulator")

st.markdown("""
### Rayleigh–Plateau Instability Analysis

This simulator predicts the stability of a photoresist jet during semiconductor coating processes.

Outputs:

- Growth-rate spectrum
- Most unstable wavelength
- Breakup time
- Breakup distance
- Validation against theory
- Process-design recommendations
""")

# ==================================================
# INPUTS
# ==================================================

st.sidebar.header("Input Parameters")

r0_mm = st.sidebar.slider(
    "Nozzle Radius r₀ (mm)",
    0.1,
    2.0,
    0.5,
    0.1
)

U = st.sidebar.slider(
    "Jet Velocity U (m/s)",
    0.1,
    10.0,
    2.0,
    0.1
)

eta_mpas = st.sidebar.slider(
    "Viscosity η (mPa·s)",
    1.0,
    200.0,
    30.0,
    1.0
)

gamma_mNm = st.sidebar.slider(
    "Surface Tension γ (mN/m)",
    10.0,
    80.0,
    30.0,
    1.0
)

L_cm = st.sidebar.slider(
    "Nozzle-Wafer Distance L (cm)",
    1.0,
    20.0,
    5.0,
    0.5
)

# ==================================================
# UNIT CONVERSION
# ==================================================

r0 = r0_mm / 1000
eta = eta_mpas / 1000
gamma = gamma_mNm / 1000
L = L_cm / 100

rho = 1000

eps = 0.02 * r0

# ==================================================
# DIMENSIONLESS NUMBERS
# ==================================================

Re = rho * U * r0 / eta

We = rho * U**2 * r0 / gamma

Ca = eta * U / gamma

Oh = eta / np.sqrt(rho * gamma * r0)

# ==================================================
# DISPERSION RELATION
# ==================================================

def growth_rate(x):

    base = (
        gamma /
        (rho * r0**3)
    ) * x**2 * (1 - x**2)

    base = np.maximum(base, 0)

    omega = np.sqrt(base)

    damping = 1 / (1 + 3 * Oh * x**2)

    return omega * damping


x = np.linspace(
    0.01,
    1.2,
    500
)

omega = growth_rate(x)

idx = np.argmax(omega)

omega_max = omega[idx]

if omega_max < 1e-12:
    omega_max = 1e-12

x_max = x[idx]

k_max = x_max / r0

lambda_max = 2 * np.pi / k_max

# ==================================================
# BREAKUP
# ==================================================

tb = np.log(r0 / eps) / omega_max

Lb = U * tb

# ==================================================
# RESULTS
# ==================================================

left, right = st.columns([2,1])

with left:

    st.subheader("Growth-Rate Spectrum")

    fig = go.Figure()

    fig.add_trace(
        go.Scatter(
            x=x,
            y=omega,
            mode="lines",
            name="ω(k)"
        )
    )

    fig.add_vline(
        x=x_max,
        line_dash="dash"
    )

    fig.update_layout(
        xaxis_title="k r₀",
        yaxis_title="ω (1/s)",
        height=450
    )

    st.plotly_chart(
        fig,
        use_container_width=True
    )

with right:

    st.subheader("Key Results")

    st.metric(
        "Most Unstable k·r₀",
        f"{x_max:.3f}"
    )

    st.metric(
        "λmax",
        f"{lambda_max*1000:.2f} mm"
    )

    st.metric(
        "Breakup Time",
        f"{tb*1000:.2f} ms"
    )

    st.metric(
        "Breakup Distance",
        f"{Lb*100:.2f} cm"
    )

    if Lb > L:

        st.success(
            "Jet reaches wafer before breakup"
        )

    else:

        st.error(
            "Breakup occurs before wafer"
        )

# ==================================================
# DIMENSIONLESS NUMBERS
# ==================================================

st.subheader("Dimensionless Numbers")

c1,c2,c3,c4 = st.columns(4)

c1.metric("Re", f"{Re:.1f}")
c2.metric("We", f"{We:.1f}")
c3.metric("Ca", f"{Ca:.3f}")
c4.metric("Oh", f"{Oh:.3f}")

# ==================================================
# JET DEFORMATION
# ==================================================

st.subheader("Jet Deformation")

safe_time = min(tb, 0.05)

t_ms = st.slider(
    "Time (ms)",
    0.0,
    float(safe_time*1000),
    0.0,
    0.5
)

t = t_ms / 1000

z = np.linspace(
    0,
    min(max(Lb,0.01),0.15),
    500
)

amp = eps * np.exp(
    omega_max * t
)

amp = min(
    amp,
    0.8*r0
)

r = r0 + amp*np.cos(
    k_max*z
)

fig2 = go.Figure()

fig2.add_trace(
    go.Scatter(
        x=z*100,
        y=r*1000,
        mode="lines"
    )
)

fig2.add_trace(
    go.Scatter(
        x=z*100,
        y=-r*1000,
        mode="lines",
        fill="tonexty"
    )
)

fig2.update_layout(
    xaxis_title="Distance (cm)",
    yaxis_title="Radius (mm)",
    height=450
)

st.plotly_chart(
    fig2,
    use_container_width=True
)

# ==================================================
# VALIDATION
# ==================================================

st.subheader("Validation")

lambda_theory = 9.02 * r0

error = (
    abs(
        lambda_max - lambda_theory
    )
    / lambda_theory
    * 100
)

v1,v2,v3 = st.columns(3)

v1.metric(
    "Theory λmax",
    f"{lambda_theory*1000:.2f} mm"
)

v2.metric(
    "Simulation λmax",
    f"{lambda_max*1000:.2f} mm"
)

v3.metric(
    "Error (%)",
    f"{error:.2f}"
)

# ==================================================
# DESIGN INSIGHT
# ==================================================

st.subheader("Process Design Insight")

if Oh > 0.3:

    st.success(
        "High viscosity suppresses instability and delays breakup."
    )

elif We > 10:

    st.warning(
        "Inertial effects are significant. Jet breakup may occur rapidly."
    )

else:

    st.info(
        "Surface tension dominates the instability mechanism."
    )

st.markdown("""
### Recommendations

- Increase viscosity to suppress disturbance growth.
- Reduce nozzle-to-wafer distance.
- Minimize pressure fluctuations.
- Operate near moderate Weber numbers.
- Monitor Ohnesorge number for stability control.
""")