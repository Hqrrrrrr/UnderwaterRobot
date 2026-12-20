"""Coupled electromechanical + hydrodynamic VBS dynamic model for the dual-syringe 310g robot.

NOTE: This is a Python reduced-order physical/mathematical model (NOT direct Fluent CFD).
It uses exact geometry/mass/inertia from CAD/MAT18/WALL310/SUB310 and hydrodynamic drag/damping
calibrated from PROP310 (and updated with SUB310 once Fluent finishes).
"""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]

import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

SUB_DIR = Path(_REPO_ROOT / "CFD" / "Submerged_Propulsion")
PROP_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
OUT_DIR = Path(_REPO_ROOT / "Data" / "Buoyancy_System")

# Known geometry / hardware baseline
RHO_W = 1000.0        # kg/m^3
G_ACC = 9.81          # m/s^2
P_ATM = 101325.0      # Pa
M_EMPTY_KG = 0.654320240645
V_SUB_CM3 = 674.839834392117  # WALL310 CAD fully submerged volume (cm^3)
V_SUB_M3 = V_SUB_CM3 * 1e-6
STROKE_MAX_MM = 50.5
STROKE_MAX_M = STROKE_MAX_MM * 1e-3
LEAD_M = 0.0020       # T6x2 leadscrew lead = 2.0 mm/rev
SYRINGE_ID_MM = 22.0  # nominal updated ID (sensitivity checks 21.6 mm)


def extract_buoyancy_curve() -> tuple[np.ndarray, np.ndarray]:
    """Extract exact submerged volume V_sub(y_cg) curve from 0.25 mm hull voxel grid for smooth surface crossing."""
    raw = np.fromfile(PROP_DIR / "geom_build" / "grid", dtype=np.uint8).reshape((1000, 672, 288))
    # Voxels along Y (axis 2): 288 slices of 0.25 mm -> vertical height 72 mm
    # Area per Y-slice in cm^2: each voxel is 0.025*0.025*0.025 cm^3
    slice_vol_cm3 = (raw != 0).sum(axis=(0, 1)).astype(float) * (0.025 ** 3)
    # Normalize to exact V_SUB_CM3 (CAD hull volume)
    slice_vol_cm3 *= V_SUB_CM3 / max(slice_vol_cm3.sum(), 1e-6)
    cum_vol_m3 = np.cumsum(slice_vol_cm3) * 1e-6  # submerged vol when waterline is at slice top
    # Waterline relative to CG_empty_Y = -8.01 mm; grid Y origin = -38.0 mm
    y_edges_m = (-38.0 + (np.arange(288) + 1) * 0.25 - (-8.009856)) * 1e-3
    # Depth h = -y_cg (positive downward): when h is large positive, waterline is far above CG -> full V_SUB_M3
    # wl_rel_cg = h
    wl_rel_cg = y_edges_m
    return wl_rel_cg, cum_vol_m3


class VBSParams:
    def __init__(self, **kw):
        # Known / baseline
        self.rho_w = kw.get("rho_w", RHO_W)
        self.m_empty = kw.get("m_empty", M_EMPTY_KG)
        self.V_sub = kw.get("V_sub", V_SUB_M3)
        self.syringe_id_mm = kw.get("syringe_id_mm", SYRINGE_ID_MM)
        self.lead_m = kw.get("lead_m", LEAD_M)
        self.V_air0_m3 = kw.get("V_air0_m3", 280e-6)       # Assumed internal sealed air volume (m^3)

        # Electromechanical assumptions (GM12-1215R 12V 1:100 gearmotor operated at 7.4V 2S LiPo)
        self.V_supply = kw.get("V_supply", 7.4)            # V
        self.rpm_noload_12v = kw.get("rpm_noload_12v", 150.0)  # assumed 12V 1:100 output no-load RPM
        self.stall_torque_12v = kw.get("stall_torque_12v", 0.20) # N*m assumed stall torque at 12V
        self.stall_current_12v = kw.get("stall_current_12v", 0.80) # A assumed
        self.eta_screw = kw.get("eta_screw", 0.38)         # T6x2 trapezoidal brass nut efficiency (0.30-0.50)
        self.F_friction_N = kw.get("F_friction_N", 6.0)    # dual-syringe O-ring Coulomb friction (2-12 N)
        self.c_visc_piston = kw.get("c_visc_piston", 50.0) # N/(m/s) viscous seal + water drag
        self.R_tube_Pa_per_m3s = kw.get("R_tube", 2.0e8)   # tubing + tee pressure loss coefficient
        self.rev_deadtime_s = kw.get("rev_deadtime_s", 0.15) # H-bridge reversal deadtime

        # Hydrodynamic parameters calibrated from SUB_B_0p15N (0.15N/prop -> 0.372 m/s submerged)
        # Submerged surge: 2*0.15 = 0.30 N -> 0.372 m/s => 0.5*rho*CdA_z = 0.30 / 0.372^2 = 2.168 N/(m/s)^2
        self.CdA_z = kw.get("CdA_z", 0.00434)              # m^2 (calibrated from SUB_B_0p15N)
        # Heave: much larger projected area (~0.015 m^2, Cd ~ 1.0-1.2)
        self.CdA_y = kw.get("CdA_y", 0.018)                # m^2
        self.m_add_z = kw.get("m_add_z", 0.08)             # kg added mass surge
        self.m_add_y = kw.get("m_add_y", 0.65)             # kg added mass heave (ellipsoidal approx)
        self.BG_y = kw.get("BG_y", 0.005216)               # m (WALL310 neutral)
        self.BG_z_offset = kw.get("BG_z_offset", 0.0)      # m ballast CG shift sensitivity
        self.Ixx = kw.get("Ixx", 2.05e-3)                  # kg*m^2
        self.Ixx_add = kw.get("Ixx_add", 1.80e-3)          # kg*m^2 pitch added inertia
        self.c_pitch_lin = kw.get("c_pitch_lin", 0.012)    # N*m/(rad/s)
        self.c_pitch_quad = kw.get("c_pitch_quad", 0.030)  # N*m/(rad/s)^2
        self.thr_y_m = kw.get("thr_y_m", 0.00114)          # m thruster above CG
        self.thrust_pitch_coeff = kw.get("thrust_pitch_coeff", -0.003) # hydrodynamic bow-down coupling

    @property
    def A_dual_m2(self) -> float:
        r_m = 0.5 * self.syringe_id_mm * 1e-3
        return 2.0 * np.pi * r_m * r_m

    @property
    def mL_per_mm(self) -> float:
        return self.A_dual_m2 * 1e3  # m^3/m = L/m = mL/mm

    @property
    def mL_per_m(self) -> float:
        return self.A_dual_m2 * 1e6  # mL/m

    @property
    def V_max_m3(self) -> float:
        return self.A_dual_m2 * STROKE_MAX_M

    @property
    def rpm_noload(self) -> float:
        return self.rpm_noload_12v * (self.V_supply / 12.0)

    @property
    def stall_torque(self) -> float:
        return self.stall_torque_12v * (self.V_supply / 12.0)

    def motor_step(self, u_cmd: float, L_m: float, depth_m: float) -> dict:
        """Compute piston velocity dL/dt, torque, axial force, power for normalized command u_cmd in [-1, 1]."""
        # Hard limits
        if (L_m <= 0.0 and u_cmd < 0.0) or (L_m >= STROKE_MAX_M and u_cmd > 0.0):
            u_cmd = 0.0
        if abs(u_cmd) < 1e-3:
            return {"dL_dt": 0.0, "F_ax_N": 0.0, "T_req_Nm": 0.0, "I_A": 0.0, "P_W": 0.0, "stalled": False}

        # Internal sealed air pressure (Boyle's law)
        V_air = max(self.V_air0_m3 - self.A_dual_m2 * L_m, 0.2 * self.V_air0_m3)
        P_in = P_ATM * (self.V_air0_m3 / V_air)
        P_ext = P_ATM + self.rho_w * G_ACC * max(depth_m, 0.0)
        dP = P_ext - P_in  # positive = outside water pushes pistons inward (assists intake, resists expel)

        dir_s = np.sign(u_cmd)  # +1 intake (increase L), -1 expel (decrease L)
        # Axial force required from leadscrew (positive magnitude opposing motion)
        # When intake (+1): F_load = friction - dP * A_dual (positive dP assists intake!)
        # When expel (-1):  F_load = friction + dP * A_dual (positive dP resists expel!)
        F_pressure_assist = dP * self.A_dual_m2
        F_static = self.F_friction_N - dir_s * F_pressure_assist

        # Approximate motor speed-torque curve (linear DC motor scaled by |u_cmd| PWM)
        duty = min(abs(u_cmd), 1.0)
        omega_nl = (self.rpm_noload * duty) * (2.0 * np.pi / 60.0)
        T_stall = self.stall_torque * duty
        v_nl = omega_nl * self.lead_m / (2.0 * np.pi)

        # Solve linear damping + tubing loss for steady piston speed v_mag >= 0
        # T_req = (F_static + c_eff * v_mag) * lead / (2*pi*eta)
        # omega = omega_nl * (1 - T_req / T_stall)
        c_eff = self.c_visc_piston + self.R_tube_Pa_per_m3s * (self.A_dual_m2 ** 2)
        k_t = self.lead_m / (2.0 * np.pi * self.eta_screw)
        T_static = max(F_static, 0.0) * k_t
        if T_static >= T_stall:
            # Stalled
            I_stall = self.stall_current_12v * (self.V_supply / 12.0) * duty
            return {"dL_dt": 0.0, "F_ax_N": F_static, "T_req_Nm": T_static, "I_A": I_stall, "P_W": self.V_supply * I_stall, "stalled": True}

        # Linear solve: v_mag = v_nl * (1 - (T_static + k_t*c_eff*v_mag)/T_stall)
        denom = 1.0 + v_nl * (k_t * c_eff) / max(T_stall, 1e-6)
        v_mag = v_nl * (1.0 - T_static / max(T_stall, 1e-6)) / denom
        v_mag = max(v_mag, 0.0)
        F_ax = max(F_static + c_eff * v_mag, 0.0)
        T_req = F_ax * k_t
        I_load = (self.stall_current_12v * (self.V_supply / 12.0)) * (T_req / max(self.stall_torque, 1e-6))
        I_load = max(I_load, 0.04)  # no-load quiescent current
        P_elec = self.V_supply * I_load * duty
        return {"dL_dt": dir_s * v_mag, "F_ax_N": F_ax, "T_req_Nm": T_req, "I_A": I_load, "P_W": P_elec, "stalled": False}


def simulate_mission(
    params: VBSParams,
    wl_curve: tuple[np.ndarray, np.ndarray],
    target_depth_m: float = 0.50,
    controller: str = "D",
    dt: float = 0.02,
    t_end: float = 75.0,
    thrust_cruise_per_prop: float = 0.15,
) -> dict:
    """Simulate full 9-stage mission: float -> intake -> dive -> brake -> hover -> cruise -> coast -> expel -> surface."""
    wl_rel, wl_vol = wl_curve
    L_neutral = (params.V_sub * params.rho_w - params.m_empty) / (params.A_dual_m2 * params.rho_w)

    # State: depth h (m, +down), vz_h (m/s, +down), surge z (m), u_z (m/s), pitch th (rad, +bow-up), q (rad/s), L (m)
    h = 0.0227  # initial surface floating CG depth (~22.7 mm below waterline)
    # Solve exact initial floating depth for L=0
    V_req0 = params.m_empty / params.rho_w
    h = float(np.interp(V_req0, wl_vol, wl_rel))
    vh = 0.0
    z_fwd = 0.0
    uz = 0.0
    th = 0.0
    q_rate = 0.0
    L = 0.0

    # Controller state
    integ = 0.0
    prev_dir = 0.0
    dead_timer = 0.0
    n_starts = 0
    was_running = False
    energy_J = 0.0
    cum_travel_m = 0.0

    # Stage timing for 9-stage mission
    t_dive_start = 3.0
    t_cruise_start = 25.0
    t_cruise_end = 37.0
    t_coast_end = 45.0
    t_surface_start = 45.0

    hist = []
    n_steps = int(round(t_end / dt))
    for k in range(n_steps):
        t = k * dt
        # Determine mission phase & commanded thrust
        if t < t_dive_start:
            stage = 1  # surface float
            T_prop = 0.0
            u_raw = 0.0
        elif t < t_surface_start:
            if t < t_cruise_start:
                T_prop = 0.0
                stage = 2 if (L < L_neutral + 0.002 and h < 0.08) else (3 if vh > 0.04 and h < target_depth_m - 0.06 else (4 if abs(h - target_depth_m) > 0.03 else 5))
            elif t < t_cruise_end:
                phase_r = np.clip((t - t_cruise_start) / 0.2, 0.0, 1.0)
                T_prop = 2.0 * thrust_cruise_per_prop * phase_r * phase_r * (3.0 - 2.0 * phase_r)
                stage = 6  # cruise
            else:
                T_prop = 0.0
                stage = 7  # coast & recover

            err = target_depth_m - h  # + means need to go deeper (intake, u>0)
            if controller == "A":
                # Open-loop timed intake -> neutral -> expel
                if L < L_neutral + 0.007 and t < t_dive_start + 12.0:
                    u_raw = 1.0
                elif L > L_neutral and t < t_dive_start + 17.5:
                    u_raw = -1.0
                else:
                    u_raw = 0.0
            elif controller == "B":
                # Staged bang-bang switching on (h, vh)
                if err > 0.06 and vh < 0.09:
                    u_raw = 1.0 if L < L_neutral + 0.012 else 0.0
                elif err < -0.06 and vh > -0.09:
                    u_raw = -1.0 if L > max(L_neutral - 0.012, 0.0) else 0.0
                elif abs(err) <= 0.06:
                    # return toward neutral to stop
                    if L > L_neutral + 0.0005:
                        u_raw = -0.8
                    elif L < L_neutral - 0.0005:
                        u_raw = 0.8
                    else:
                        u_raw = 0.0
                else:
                    u_raw = 0.0
            elif controller == "C":
                # Classical PID on depth (mapped to stroke command around L_neutral)
                Kp, Ki, Kd = 0.06, 0.004, 0.08
                integ = np.clip(integ + err * dt, -3.0, 3.0)
                L_sp = np.clip(L_neutral + Kp * err + Ki * integ - Kd * vh, 0.0, STROKE_MAX_M)
                u_raw = np.clip((L_sp - L) / 0.0015, -1.0, 1.0)
                if abs(L_sp - L) < 0.00015:
                    u_raw = 0.0
            else:
                # Scheme D: predictive braking + velocity feedback + anti-windup + deadband
                Kp, Ki, Kd = 0.075, 0.006, 0.14
                # Predict stopping distance offset: brake earlier when moving fast toward target
                h_pred = h + 2.8 * vh
                e_pred = target_depth_m - h_pred
                dL_unsat = Kp * e_pred + Ki * integ - Kd * vh
                L_sp_unsat = L_neutral + dL_unsat
                L_sp = np.clip(L_sp_unsat, 0.0, STROKE_MAX_M)
                # Anti-windup conditional integration
                if (L_sp == L_sp_unsat) and abs(err) < 0.25:
                    integ = np.clip(integ + err * dt, -2.5, 2.5)
                # Schmitt-trigger hysteresis deadband to minimize motor chattering
                e_l = L_sp - L
                if abs(err) < 0.025 and abs(vh) < 0.018 and abs(L - L_neutral) < 0.0008:
                    u_raw = 0.0
                elif abs(e_l) < 0.0012 and abs(vh) < 0.030:
                    u_raw = 0.0
                else:
                    u_raw = np.clip(e_l / 0.0025, -1.0, 1.0)
        else:
            T_prop = 0.0
            if L > 0.0:
                u_raw = -1.0
                stage = 8  # expel
            else:
                u_raw = 0.0
                stage = 9  # resurface & float

        # Motor reversal deadtime
        cur_dir = np.sign(u_raw) if abs(u_raw) > 0.05 else 0.0
        if cur_dir != 0.0 and prev_dir != 0.0 and cur_dir != prev_dir:
            dead_timer = params.rev_deadtime_s
        if dead_timer > 0.0:
            u_cmd = 0.0
            dead_timer = max(dead_timer - dt, 0.0)
        else:
            u_cmd = u_raw
        if cur_dir != 0.0:
            prev_dir = cur_dir
        is_running = abs(u_cmd) > 0.05
        if is_running and not was_running:
            n_starts += 1
        was_running = is_running

        mot = params.motor_step(u_cmd, L, h)
        dL_dt = mot["dL_dt"]
        L_next = float(np.clip(L + dL_dt * dt, 0.0, STROKE_MAX_M))
        dL_actual = L_next - L
        cum_travel_m += abs(dL_actual)
        energy_J += mot["P_W"] * dt

        # Time-varying mass & buoyancy (no double counting)
        m_w = params.A_dual_m2 * L * params.rho_w
        m_tot = params.m_empty + m_w
        V_disp = float(np.interp(h, wl_rel, wl_vol))
        F_buoy = params.rho_w * G_ACC * V_disp
        F_grav = m_tot * G_ACC

        # Heave dynamics (+down)
        F_drag_h = 0.5 * params.rho_w * params.CdA_y * vh * abs(vh)
        # Waterline crossing damping boost
        wl_fac = 1.0 if (0.0 < V_disp < 0.99 * params.V_sub) else 0.0
        F_drag_h += wl_fac * 2.5 * vh
        # Coupling lift/dive from thrust & pitch: -T_prop * sin(th) (+th is bow-up -> pushes UP -> reduces h)
        F_thr_h = -T_prop * np.sin(th)
        ah = (F_grav - F_buoy - F_drag_h + F_thr_h) / (m_tot + params.m_add_y)

        # Surge dynamics (+forward)
        F_drag_z = 0.5 * params.rho_w * params.CdA_z * uz * abs(uz)
        az = (T_prop * np.cos(th) - F_drag_z) / (m_tot + params.m_add_z)

        # Pitch dynamics (+bow-up): BG_z shift from piston & water column
        # Reference: WALL310 L_neutral gives BG_z ≈ 0; shift relative to L_neutral
        # Approximate exact shift from trim.json: L=0 -> +4.45° (+Z_G shifted -0.40 mm), L_n -> 0°, L=50.5 -> +3.5°
        z_g_shift = (-0.00040 * ((L - L_neutral) / max(L_neutral, 1e-3)) ** 2) + params.BG_z_offset
        BG_z = z_g_shift  # positive means B forward of G -> bow-up
        M_rest = m_tot * G_ACC * (BG_z * np.cos(th) - params.BG_y * np.sin(th))
        M_thr = -params.thr_y_m * T_prop + params.thrust_pitch_coeff * T_prop
        M_damp = params.c_pitch_lin * q_rate + params.c_pitch_quad * q_rate * abs(q_rate)
        aq = (M_rest + M_thr - M_damp) / (params.Ixx + params.Ixx_add)

        # Semi-implicit Euler step
        vh += ah * dt
        h += vh * dt
        uz += az * dt
        z_fwd += uz * dt
        q_rate += aq * dt
        th += q_rate * dt
        L = L_next

        hist.append([t, stage, h, vh, z_fwd, uz, np.degrees(th), L * 1000.0, L * params.mL_per_m,
                     u_cmd, mot["F_ax_N"], mot["T_req_Nm"], mot["P_W"], energy_J, T_prop, (F_buoy - F_grav) / G_ACC * 1000.0])

    arr = np.array(hist)
    # Metrics computed over dive/hover window [t_dive_start, t_cruise_start]
    t_arr, h_arr, vh_arr = arr[:, 0], arr[:, 2], arr[:, 3]
    dive_m = (t_arr >= t_dive_start) & (t_arr <= t_cruise_start)
    hov_m = (t_arr >= t_cruise_start - 3.0) & (t_arr <= t_cruise_start)
    cru_m = (t_arr >= t_cruise_start) & (t_arr <= t_cruise_end)
    asc_m = (t_arr >= t_surface_start)

    reached = np.where((t_arr >= t_dive_start) & (h_arr >= 0.90 * target_depth_m))[0]
    t_rise = float(t_arr[reached[0]] - t_dive_start) if len(reached) else None
    overshoot = float(max(h_arr[dive_m].max() - target_depth_m, 0.0))
    ss_err = float(np.mean(h_arr[hov_m] - target_depth_m))
    cruise_drift = float(h_arr[cru_m].max() - h_arr[cru_m].min()) if cru_m.any() else 0.0

    return {
        "data": arr,
        "columns": ["t_s", "stage", "depth_m", "vh_mps", "z_fwd_m", "uz_mps", "pitch_deg", "L_mm",
                    "water_mL", "u_cmd", "F_ax_N", "T_req_Nm", "P_W", "energy_J", "thrust_N", "buoy_surplus_g"],
        "metrics": {
            "controller": controller,
            "target_depth_m": target_depth_m,
            "L_neutral_mm": float(L_neutral * 1000.0),
            "t_rise_90pct_s": t_rise,
            "max_dive_speed_mps": float(vh_arr[dive_m].max()),
            "max_ascent_speed_mps": float(-vh_arr[asc_m].min()),
            "max_overshoot_m": overshoot,
            "steady_error_m": ss_err,
            "cruise_depth_span_m": cruise_drift,
            "max_F_ax_N": float(arr[:, 10].max()),
            "max_T_req_mNm": float(arr[:, 11].max() * 1000.0),
            "motor_starts": int(n_starts),
            "cum_travel_mm": float(cum_travel_m * 1000.0),
            "total_energy_J": float(energy_J),
            "final_surface_depth_m": float(h_arr[-1]),
        },
    }


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    wl_curve = extract_buoyancy_curve()
    p_base = VBSParams()

    print(f"VBS baseline: mL/mm={p_base.mL_per_mm:.4f}, V_max={p_base.V_max_m3*1e6:.3f} mL, "
          f"noload@{p_base.V_supply}V={p_base.rpm_noload:.1f} RPM, T_stall={p_base.stall_torque*1000:.1f} mN·m")

    # 1. Compare controllers A/B/C/D at 0.5 m
    ctrl_results = {}
    for c in ("A", "B", "C", "D"):
        r = simulate_mission(p_base, wl_curve, target_depth_m=0.50, controller=c)
        ctrl_results[c] = r["metrics"]
        np.savetxt(OUT_DIR / f"mission_0p5m_ctrl_{c}.csv", r["data"], delimiter=",", header=",".join(r["columns"]), comments="", fmt="%.6e")
        print(f"  [0.5m Ctrl {c}] rise={r['metrics']['t_rise_90pct_s']}, over={r['metrics']['max_overshoot_m']*1000:.1f}mm, "
              f"ss_err={r['metrics']['steady_error_m']*1000:+.1f}mm, starts={r['metrics']['motor_starts']}, E={r['metrics']['total_energy_J']:.2f}J")

    # 2. Target depths 0.3, 0.5, 1.0 m with Scheme D
    depth_results = {}
    for d in (0.3, 0.5, 1.0):
        r = simulate_mission(p_base, wl_curve, target_depth_m=d, controller="D", t_end=85.0 if d == 1.0 else 75.0)
        depth_results[f"{d}m"] = r["metrics"]
        np.savetxt(OUT_DIR / f"mission_depth_{str(d).replace('.','p')}m_ctrl_D.csv", r["data"], delimiter=",", header=",".join(r["columns"]), comments="", fmt="%.6e")

    # 3. Parameter sensitivity sweep (Scheme D at 0.5 m)
    sens = []
    cases = [
        ("baseline", {}),
        ("mass_-10g", {"m_empty": M_EMPTY_KG - 0.010}),
        ("mass_-5g", {"m_empty": M_EMPTY_KG - 0.005}),
        ("mass_-3g", {"m_empty": M_EMPTY_KG - 0.003}),
        ("mass_-1g", {"m_empty": M_EMPTY_KG - 0.001}),
        ("mass_+1g", {"m_empty": M_EMPTY_KG + 0.001}),
        ("mass_+3g", {"m_empty": M_EMPTY_KG + 0.003}),
        ("mass_+5g", {"m_empty": M_EMPTY_KG + 0.005}),
        ("mass_+10g", {"m_empty": M_EMPTY_KG + 0.010}),
        ("syringe_ID_21p6mm", {"syringe_id_mm": 21.6}),
        ("rpm_-30pct", {"rpm_noload_12v": 105.0}),
        ("rpm_+30pct", {"rpm_noload_12v": 195.0}),
        ("friction_2N", {"F_friction_N": 2.0}),
        ("friction_12N", {"F_friction_N": 12.0}),
        ("supply_12V", {"V_supply": 12.0}),
        ("rho_1025_seawater", {"rho_w": 1025.0}),
        ("Vair_150mL", {"V_air0_m3": 150e-6}),
        ("Vair_400mL", {"V_air0_m3": 400e-6}),
        ("ballast_shift_+5mm", {"BG_z_offset": -0.00237}),  # 310g*5mm / 654g
        ("ballast_shift_-5mm", {"BG_z_offset": +0.00237}),
    ]
    for name, kw in cases:
        pm = VBSParams(**kw)
        r = simulate_mission(pm, wl_curve, target_depth_m=0.50, controller="D")
        sens.append({"case": name, **r["metrics"]})

    summary = {
        "model_type": "Python coupled electromechanical + reduced-order hydrodynamic model (NOT direct Fluent CFD)",
        "baseline_params": {
            "m_empty_g": M_EMPTY_KG * 1000.0,
            "V_sub_cm3": V_SUB_CM3,
            "mL_per_mm": p_base.mL_per_mm,
            "V_max_mL": p_base.V_max_m3 * 1e6,
            "supply_V": p_base.V_supply,
            "lead_mm": p_base.lead_m * 1000.0,
            "eta_screw_assumed": p_base.eta_screw,
            "F_friction_assumed_N": p_base.F_friction_N,
            "V_air0_assumed_mL": p_base.V_air0_m3 * 1e6,
        },
        "controllers_0p5m": ctrl_results,
        "depths_ctrl_D": depth_results,
        "sensitivity_0p5m_ctrl_D": sens,
    }
    (OUT_DIR / "vbs_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Plot 1: Controller comparison at 0.5 m
    fig, axs = plt.subplots(2, 2, figsize=(12, 8), dpi=140, sharex=True)
    pal = [("A", "方案A: 开环定时", "#64748b"), ("B", "方案B: 分阶段开关", "#d97706"),
           ("C", "方案C: 经典PID", "#2563eb"), ("D", "方案D: 预测制动+抗饱和", "#007f91")]
    for c, lbl, col in pal:
        d = np.loadtxt(OUT_DIR / f"mission_0p5m_ctrl_{c}.csv", delimiter=",", skiprows=1)
        axs[0, 0].plot(d[:, 0], d[:, 2], color=col, lw=1.8, label=lbl)
        axs[0, 1].plot(d[:, 0], d[:, 7], color=col, lw=1.6, label=lbl)
        axs[1, 0].plot(d[:, 0], d[:, 3], color=col, lw=1.6, label=lbl)
        axs[1, 1].plot(d[:, 0], d[:, 13], color=col, lw=1.6, label=lbl)
    axs[0, 0].axhline(0.5, color="#dc2626", ls="--", lw=1.0, label="目标 0.5m")
    axs[0, 0].invert_yaxis(); axs[0, 0].set_ylabel("深度 h (m)"); axs[0, 0].set_title("深度跟踪对比 (0.5 m)")
    axs[0, 1].set_ylabel("注射筒行程 L (mm)"); axs[0, 1].set_title("活塞行程时程")
    axs[1, 0].set_ylabel("垂向速度 vh (m/s, +下潜)"); axs[1, 0].set_xlabel("时间 t (s)")
    axs[1, 1].set_ylabel("累计能耗 (J)"); axs[1, 1].set_xlabel("时间 t (s)")
    for ax in axs.ravel():
        ax.grid(alpha=0.25); ax.legend(fontsize=8)
    fig.suptitle("VBS 四种深度控制策略对比（Python 机电耦合动力学模型）", fontsize=13)
    fig.tight_layout(); fig.savefig(OUT_DIR / "fig_vbs01_control_ABCD.png"); plt.close(fig)

    # Plot 2: Target depths 0.3 / 0.5 / 1.0 m (Scheme D)
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5), dpi=140)
    for d_val, col in [(0.3, "#2563eb"), (0.5, "#007f91"), (1.0, "#dc2626")]:
        arr = np.loadtxt(OUT_DIR / f"mission_depth_{str(d_val).replace('.','p')}m_ctrl_D.csv", delimiter=",", skiprows=1)
        axs[0].plot(arr[:, 0], arr[:, 2], color=col, lw=1.8, label=f"目标 {d_val} m")
        axs[0].axhline(d_val, color=col, ls="--", lw=0.8, alpha=0.5)
        axs[1].plot(arr[:, 0], arr[:, 11] * 1000.0, color=col, lw=1.4, label=f"目标 {d_val} m")
    axs[0].invert_yaxis(); axs[0].set_xlabel("时间 t (s)"); axs[0].set_ylabel("深度 h (m)"); axs[0].set_title("不同目标深度全流程（方案D）")
    axs[1].set_xlabel("时间 t (s)"); axs[1].set_ylabel("需求电机扭矩 (mN·m)"); axs[1].set_title("丝杆驱动扭矩需求")
    for ax in axs:
        ax.grid(alpha=0.25); ax.legend()
    fig.tight_layout(); fig.savefig(OUT_DIR / "fig_vbs02_depths_0p3_0p5_1p0.png"); plt.close(fig)
    print(f"Saved VBS results & plots to {OUT_DIR}")


if __name__ == "__main__":
    main()
