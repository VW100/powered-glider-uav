"""Propulsion sizing (deliverable: propulsion sizing).

Uses the Lecture 2 / Lecture 12 relations, adapted from the quadrotor example
to a fixed-wing powered glider:
  * static thrust  T = 0.1606 n^2 D^3.5 sqrt(p)        (Lecture 2, eq. 7)
  * thrust in flight T = Ct rho n^2 D^4, Ct = k1 - k2 J  (Lecture 2, eqs. 1-2)
  * ideal static power P = sqrt(2 T^3 / (pi rho D^2))     (Lecture 2, eq. 8)
  * P_out = T V,  P_in = P_out / eta_p,  P_motor = P_in / eta_m   (eqs. 3, 10, 11)
  * battery power = V x I                                           (eq. 12)
  * level flight: T = D (Lecture 12, eq. 12); climb: T = D + W sin(gamma)
n in revolutions per second, D and p in metres.
"""
import math
import numpy as np

IN = 0.0254


def static_thrust(n, D, p):
    return 0.1606 * n ** 2 * D ** 3.5 * math.sqrt(p)


def momentum_power(T, D, rho):
    return math.sqrt(2.0 * T ** 3 / (math.pi * rho * D ** 2))


class Prop:
    def __init__(self, d_in, p_in, rho, J0_over_pd):
        self.d_in, self.p_in = d_in, p_in
        self.D, self.p, self.rho = d_in * IN, p_in * IN, rho
        self.k1 = 0.1606 * math.sqrt(self.p / self.D) / rho     # Ct at J = 0, consistent with eq. 7
        self.J0 = J0_over_pd * self.p / self.D                   # zero-thrust advance ratio
        self.k2 = self.k1 / self.J0

    @property
    def label(self):
        return f"{self.d_in:g}x{self.p_in:g}"

    def thrust(self, n, V):
        J = V / (n * self.D)
        return max(self.k1 - self.k2 * J, 0.0) * self.rho * n ** 2 * self.D ** 4

    def rps_for_thrust(self, T, V):
        a = self.k1 * self.rho * self.D ** 4
        b = self.k2 * self.rho * self.D ** 3 * V
        return (b + math.sqrt(b * b + 4 * a * T)) / (2 * a)


def size(W, V_op, V_climb, drag_fn, cfg, rho, mission):
    """drag_fn(V) -> drag [N] of the trimmed aircraft in level flight."""
    P = cfg.PROPULSION
    cells = cfg.BATTERY_CATALOG[0]["cells"]
    Vb = P["cell_voltage_nominal"] * cells
    eta_chain = P["eta_motor"] * P["eta_esc"]
    T_cr = drag_fn(V_op)
    T_cl = drag_fn(V_climb) + W * mission["target_climb_rate_mps"] / V_climb
    T_launch = mission["min_static_thrust_to_weight"] * W
    cands = []
    for d_in, p_in in P["prop_candidates_in"]:
        pr = Prop(d_in, p_in, rho, P["J0_over_pd"])
        n_launch = math.sqrt(T_launch / (0.1606 * pr.D ** 3.5 * math.sqrt(pr.p)))
        n_climb = pr.rps_for_thrust(T_cl, V_climb)
        n_req = max(n_launch, n_climb) * P["throttle_headroom"]
        kv_req = n_req * 60.0 / (Vb * P["rpm_load_factor"])
        kv = next((k for k in P["motor_kv_options"] if k >= kv_req), P["motor_kv_options"][-1])
        n_max = kv * Vb * P["rpm_load_factor"] / 60.0
        T_static_max = static_thrust(n_max, pr.D, pr.p)
        P_shaft_max = momentum_power(T_static_max, pr.D, rho) / P["figure_of_merit_static"]
        P_elec_max = P_shaft_max / eta_chain
        I_max = P_elec_max / Vb
        n_cr = pr.rps_for_thrust(T_cr, V_op)
        pitch_speed = n_max * pr.p
        ok = (d_in <= P["max_prop_diameter_in"] and
              pitch_speed >= P["min_pitch_speed_ratio"] * V_op and
              T_static_max >= T_launch and n_max >= n_climb)
        cands.append({
            "prop": pr.label, "d_in": d_in, "p_in": p_in, "n_launch_rps": n_launch,
            "n_climb_rps": n_climb, "kv_required": kv_req, "kv": kv, "n_max_rps": n_max,
            "rpm_max": n_max * 60, "T_static_max_N": T_static_max, "P_elec_max_W": P_elec_max,
            "I_max_A": I_max, "pitch_speed_mps": pitch_speed, "n_cruise_rps": n_cr,
            "rpm_fraction_cruise": n_cr / n_max, "tip_mach": math.pi * pr.D * n_max / 340.0,
            "feasible": ok, "k1": pr.k1, "k2": pr.k2, "J0": pr.J0,
        })
    feas = [c for c in cands if c["feasible"]] or cands
    best = min(feas, key=lambda c: c["P_elec_max_W"])
    esc = next((a for a in P["esc_options_A"] if a >= 1.3 * best["I_max_A"]), P["esc_options_A"][-1])
    prop = Prop(best["d_in"], best["p_in"], rho, P["J0_over_pd"])
    return {"candidates": cands, "selected": best, "esc_A": esc, "battery_voltage": Vb,
            "T_cruise_N": T_cr, "T_climb_N": T_cl, "T_launch_req_N": T_launch,
            "V_climb": V_climb, "prop_obj": prop}


def electrical_power(P_aero, eta_p, cfg):
    P = cfg.PROPULSION
    return P_aero / (eta_p * P["eta_motor"] * P["eta_esc"]) + P["avionics_power_W"]


def climb_performance(prop, n_max, W, drag_fn, speeds):
    """Rate of climb available at full throttle: RC = (T - D) V / W."""
    out = []
    for V in speeds:
        T = prop.thrust(n_max, V)
        D = drag_fn(V)
        out.append((V, T, D, (T - D) * V / W))
    arr = np.array(out)
    return {"V": arr[:, 0], "T_avail": arr[:, 1], "D": arr[:, 2], "RC": arr[:, 3]}


def select_battery(catalog, mission_energy_J, P_cruise_elec, I_max, mission, cfg):
    rows = []
    for b in catalog:
        Vb = cfg.PROPULSION["cell_voltage_nominal"] * b["cells"]
        E_total = Vb * b["capacity_mAh"] / 1000.0 * 3600.0
        E_use = E_total * mission["battery_usable_fraction"]
        t_end = E_use / P_cruise_elec / 60.0
        I_cont = b["C"] * b["capacity_mAh"] / 1000.0
        reserve = 1.0 - mission_energy_J / E_use
        ok = (reserve >= mission["energy_reserve_fraction"] and
              t_end >= mission["endurance_target_min"] and I_max <= 0.8 * I_cont)
        rows.append({**b, "E_total_Wh": E_total / 3600, "E_usable_Wh": E_use / 3600,
                     "endurance_level_min": t_end, "mission_reserve_fraction": reserve,
                     "I_continuous_A": I_cont, "feasible": ok})
    feas = [r for r in rows if r["feasible"]]
    chosen = min(feas, key=lambda r: r["mass_g"]) if feas else max(rows, key=lambda r: r["capacity_mAh"])
    return chosen, rows
