"""Theory tab: the governing equations, models, and assumptions used by the
simulator, rendered as LaTeX (matplotlib mathtext) on a scrollable canvas.

Static content, built once at construction. Kept as data (a list of
(style, text) rows) so adding a section is a one-line edit; matplotlib's
mathtext renders the $...$ math without needing a TeX installation.
"""

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QScrollArea, QVBoxLayout, QWidget


class _StaticCanvas(FigureCanvasQTAgg):
    """Read-only canvas: matplotlib's canvas normally consumes wheel events
    (its own scroll_event machinery), which starves the enclosing
    QScrollArea -- so the mouse wheel wouldn't scroll the page. Content here
    is static, so ignore() hands the event up to the scroll area."""

    def wheelEvent(self, event):
        event.ignore()

# (style, text): style is "h" heading, "e" displayed equation, "b" body text.
_CONTENT = [
    ("h", "1. Sign Convention & Core Assumptions"),
    ("b", "Level set: $\\phi > 0$ solid propellant, $\\phi < 0$ gas, $\\phi = 0$ burning front."),
    ("b", "Lumped (0-D) chamber thermodynamics: single $P_c$, ideal gas, constant flame"),
    ("b", "temperature $T_0$ (isothermal chamber), quasi-steady isentropic nozzle flow."),
    ("b", "Propellant: selectable, pressure-tabbed $(a, n, \\gamma, T_0, M)$ per band. Default"),
    ("b", "Nakka KNSB: $\\rho_p = 1750\\ \\mathrm{kg/m^3}$, 5 tabs, $\\gamma = 1.136$, $T_0 = 1520\\ \\mathrm{K}$, $M = 39.9\\ \\mathrm{g/mol}$."),

    ("h", "2. Level-Set Burnback (3-D surface regression)"),
    ("e", "$\\dfrac{\\partial \\phi}{\\partial t} + F\\,|\\nabla \\phi| = 0$"),
    ("b", "$F(x,z,t)$ = local burn rate, advanced with a Godunov upwind scheme on a cubic"),
    ("b", "voxel grid; $\\phi$ is periodically reinitialized to a signed distance field by"),
    ("b", "sub-cell-accurate fast marching, which leaves the $\\phi = 0$ surface where it is."),
    ("b", "Burning area $A_b$ from marching cubes (used for $K_n$ and the erosive model)."),

    ("h", "3. Ignition & Flame Spread"),
    ("b", "A flame front spreads from the seed height at $v_{flame} = 0.15\\ \\mathrm{m/s}$; each surface"),
    ("b", "element ignites when the arrival-time field $t_{ig}(x) \\leq t$. Full-core mode ignites"),
    ("b", "every surface at $t = 0$. Bootstrap seed pressure $P_{ig} = 0.5\\ \\mathrm{MPa}$ (since $r(0)=0$"),
    ("b", "makes $P_c = 0$ a degenerate fixed point of the ODE). An end-burning igniter charge"),
    ("e", "$\\dot m_{ig}(t) = m_{ig}/t_{ig}\\ \\ (t < t_{ig}), \\qquad 0\\ \\ \\mathrm{otherwise}$"),
    ("b", "adds a constant mass source (products at the main propellant's $T_0$, $R$) sustaining"),
    ("b", "the chamber during flame spread; $m_{ig} = 0$ recovers the seed-pressure-only bootstrap."),

    ("h", "4. Chamber Mass Balance (dynamic mode ODE)"),
    ("e", "$\\dfrac{d\\rho_c}{dt} = \\dfrac{\\dot m_{gen} - \\dot m_{out}}{V_c}, \\qquad P_c = \\rho_c R T_0$"),
    ("e", "$\\dot m_{out} = \\dfrac{C_d\\, P_c A_t}{c^*}, \\qquad \\dot m_{gen} = \\rho_p\\, \\dfrac{V_{solid}(t) - V_{solid}(t+\\Delta t)}{\\Delta t}$"),
    ("b", "The source is the volume the front actually swept (sub-voxel, smoothed Heaviside),"),
    ("b", "not $\\rho_p \\int P_b r\\, dz$: the discrete isosurface is rougher than the surface it"),
    ("b", "sweeps, so that integral over-feeds the chamber by ~11%."),
    ("b", "Integrated per macro step with RK45 (solve_ivp), holding $A_b$, $V_c$, $\\dot m_{gen}$ fixed."),
    ("b", "$V_c$ = level-set free volume + chamber volume beyond the grain envelope."),
    ("b", "After burnout the chamber blows down exponentially to $1.01\\,P_{amb}$."),

    ("h", "5. Characteristic Velocity (openMotor model)"),
    ("e", "$c^*_{ideal} = \\dfrac{\\sqrt{\\gamma R T_0}}{\\gamma\\,\\sqrt{(2/(\\gamma+1))^{(\\gamma+1)/(\\gamma-1)}}}, \\qquad R = 8314 / M$"),
    ("e", "$c^*_{delivered} = \\eta_{c^*}\\, c^*_{ideal}$"),
    ("b", "Nakka KNSB: $c^*_{ideal} = 885.1\\ \\mathrm{m/s}$. openMotor uses $\\eta_{c^*} = 1$; this simulator"),
    ("b", "exposes it, defaulting to 0.976 (the delivered/ideal ratio for legacy KNSB)."),

    ("h", "6. Burn Rate (Saint-Robert; Lenoir-Robillard erosive is optional)"),
    ("e", "$r = a\\,P_c^{\\,n} \\quad \\left[+\\ \\alpha\\, \\dfrac{G^{0.8}}{L^{0.2}}\\, e^{-\\beta \\rho_p r_0 / G}\\right]$"),
    ("b", "$(a, n)$ are selected per pressure band from the propellant's tabs. The bracketed"),
    ("b", "erosive term is OFF by default: $\\alpha$, $\\beta$ are uncalibrated placeholders, and it"),
    ("b", "raises peak $P_c$ by 7% while shortening the burn by 13%. openMotor omits it."),

    ("h", "6b. Optional Corrections (off unless set on the propellant)"),
    ("e", "$\\gamma' = \\dfrac{(1-\\psi)C_p + \\psi C_s}{(1-\\psi)C_v + \\psi C_s}, \\qquad R' = (1-\\psi)R, \\qquad a' = a\\, e^{\\sigma_p (T_g - T_{ref})}$"),
    ("b", "Equilibrium two-phase flow (Nakka): a condensed mass fraction $\\psi$ carries heat but no"),
    ("b", "gas volume, lowering $c^*$/$C_f$/$I_{sp}$ through the tab chain. Only for GAS-phase"),
    ("b", "$(\\gamma, T_0, M)$ tabs -- the built-ins are already mixture properties, so they keep $\\psi = 0$."),
    ("b", "$\\sigma_p$ scales the burn rate with grain soak temperature $T_g$ (Propellant component)."),

    ("h", "7. Quasi-1-D Port Flow (only when erosive burning is enabled)"),
    ("b", "Per z-slice: burning perimeter $P_b(z)$ and port area $A(z)$ from $\\phi$; mass flux"),
    ("e", "$G(z) = \\dfrac{1}{A(z)} \\int_0^z \\rho_p\\, r\\, P_b\\, dz'$"),
    ("b", "feeds the erosive term and a local pressure profile anchored to the lumped $P_c$."),
    ("b", "That axial gradient never exceeds 0.015 MPa here, so with erosion off $r$ is uniform."),

    ("h", "8. Thrust (isentropic $C_f$ + openMotor loss chain)"),
    ("e", "$C_{f,ideal} = \\sqrt{\\dfrac{2\\gamma^2}{\\gamma-1}\\left(\\dfrac{2}{\\gamma+1}\\right)^{\\frac{\\gamma+1}{\\gamma-1}}\\left[1-\\left(\\dfrac{P_e}{P_c}\\right)^{\\frac{\\gamma-1}{\\gamma}}\\right]} + \\dfrac{(P_e - P_{amb})\\,A_e}{P_c A_t}$"),
    ("e", "$C_{f,adj} = \\lambda_{div}\\, \\lambda_{throat}\\, \\eta_{nozzle} \\left(0.99\\, C_{f,ideal} + 0.01\\right), \\qquad F = \\max(C_{f,adj}\\, P_c A_t,\\, 0)$"),
    ("e", "$\\lambda_{div} = \\dfrac{1 + \\cos\\alpha_{div}}{2}, \\qquad \\lambda_{throat} = 0.95\\ (L_t/D_t > 0.45),\\ \\ 0.99 - 0.0333\\,L_t/D_t\\ \\mathrm{otherwise}$"),
    ("b", "$P_e$ from the isentropic area-ratio relation ($\\varepsilon = A_e/A_t$), solved with brentq."),

    ("h", "9. Star Grain Geometry (CAD-style fillets)"),
    ("b", "Tips lie exactly on the point circle $R_p$, valleys on the core circle $R_c$; both are"),
    ("b", "rounded by fillet circles of radius $r_f$ centered at $R_p - r_f$ (tip) and $R_c + r_f$ (valley)."),
    ("b", "Flanks are the internal common tangent of the two fillet circles; piecewise boundary:"),
    ("e", "$r(u) = c_t \\cos u + \\sqrt{r_f^2 - c_t^2 \\sin^2 u} \\qquad (0 \\leq u \\leq u_t,\\ \\mathrm{tip\\ arc})$"),
    ("e", "$r(u) = h\\, /\\, \\cos(u - \\varphi) \\qquad (u_t < u < u_v,\\ \\mathrm{flank})$"),
    ("e", "$r(u) = c_v \\cos(\\beta - u) - \\sqrt{r_f^2 - c_v^2 \\sin^2(\\beta - u)} \\qquad (u_v \\leq u \\leq \\beta,\\ \\mathrm{valley\\ arc})$"),
    ("b", "with $\\beta = \\pi/N$; $r_f = 0$ degenerates to the sharp 2N-gon star. Feasibility requires"),
    ("b", "the tangency ordering $u_t \\leq u_v$ (stricter than $D \\geq 2 r_f$)."),
    ("b", "Other cores: BATES, finocyl, moon burner, X-core (r(theta) about the axis);"),
    ("b", "C/D-grain, rod-and-tube, and arbitrary DXF outlines (direct 2D mask);"),
    ("b", "conical (linearly tapered core, $r_c(z) = r_{fwd} + (r_{aft}-r_{fwd})\\,z/L$, 3D SDF)."),
    ("b", "All cores support both full-core and flame-spread (partial) ignition: the"),
    ("b", "core-wall distance is r-r0(theta) for r(theta) cores, the cross-section SDF for"),
    ("b", "mask cores, and the cone-wall distance for conical."),

    ("h", "10. Reported Statistics"),
    ("e", "$K_n = \\dfrac{A_b}{A_t}, \\qquad I_t = \\int F\\, dt, \\qquad I_{sp} = \\dfrac{I_t}{m_p\\, g_0}, \\qquad C_{f,del} = \\dfrac{I_t}{A_t \\int P_c\\, dt}$"),
    ("b", "Motor designation: total-impulse class letter (A = 1.25-2.5 N·s, doubling per letter)"),
    ("b", "followed by the average thrust. Volume loading $= V_{prop}/V_{chamber}$."),
]

_LINE_H = {"h": 0.42, "e": 0.62, "b": 0.26}   # inches per row
_FONT = {"h": 13, "e": 12, "b": 10}
_PAD_ABOVE_H = 0.22                             # extra gap before a heading


class TheoryPanel(QWidget):
    def __init__(self):
        super().__init__()
        height_in = sum(_LINE_H[s] + (_PAD_ABOVE_H if s == "h" else 0.0)
                        for s, _ in _CONTENT) + 1.0
        fig = Figure(figsize=(8.6, height_in), dpi=100)
        y = 1.0 - 0.4 / height_in
        for style, text in _CONTENT:
            if style == "h":
                y -= _PAD_ABOVE_H / height_in
            kwargs = dict(fontsize=_FONT[style], va="top")
            if style == "h":
                kwargs["fontweight"] = "bold"
            x = 0.03 if style != "e" else 0.08
            fig.text(x, y, text, **kwargs)
            y -= _LINE_H[style] / height_in

        canvas = _StaticCanvas(fig)
        canvas.setFixedSize(860, int(height_in * 100))
        scroll = QScrollArea()
        scroll.setWidget(canvas)
        scroll.setAlignment(Qt.AlignmentFlag.AlignHCenter)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(scroll)
