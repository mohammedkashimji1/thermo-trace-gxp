"""
Core mathematical engine for ThermoTrace GxP v2.0 (Phase 4 Upgraded):
- USP <1079.2> Mean Kinetic Temperature (MKT) with time-weighted intervals
- Rolling 24-hour MKT evaluation per USP <1079.2> / <659>
- Newton's Law of Cooling Thermal Buffer & Vial Lag Damping
  grounded in CAS DataLoggers / CDC / NIST empirical time constants:
  * Bare Air Probe: tau = 0.0 min
  * Solid Nylon Block: tau = 31.83 min
  * Glass Beads (60 mL): tau = 32.38 min
  * Glycol Bottle (60 mL): tau = 39.71 min
  Source: https://dataloggerinc.com/resource-article/thermal-buffer-effective/
- WHO PQS E006/IN05.4 Vaccine Vial Monitor (VVM2, VVM7, VVM14, VVM30) Arrhenius kinetics
  following Goldwood & Diesburg (2018), Vaccine 36, 128-133 (PMC5736983)
- WHO Controlled Temperature Chain (CTC / ECTC) regime (40°C up to 4 days / 96h)
  following MenAfriVac / NmCV-5 ECTC guidelines (PMC7915947)
- 21 CFR Part 11 / EU GMP Annex 11 SHA-256 cryptographic record hashing
"""
from __future__ import annotations
import hashlib
import json
import math
from typing import List, Dict, Any, Optional, Tuple

# Universal gas constant in J/(mol*K) per USP <1079.2>
R_GAS_CONSTANT: float = 8.3144
# Default activation energy in kJ/mol per USP <1079.2> / USP <1150>
DEFAULT_USP_EA_KJ: float = 83.144

# Empirical thermal buffer presets from CAS DataLoggers / CDC / NIST study
THERMAL_BUFFER_PRESETS: Dict[str, Dict[str, Any]] = {
    "bare_air": {
        "id": "bare_air",
        "name": "Bare Air Probe (Unbuffered — τ = 0.0 min)",
        "tau_minutes": 0.0,
        "source_url": "https://dataloggerinc.com/resource-article/thermal-buffer-effective/",
    },
    "vial_2ml": {
        "id": "vial_2ml",
        "name": "Unbuffered 2 mL Glass Vaccine Vial (τ = 12.0 min)",
        "tau_minutes": 12.0,
        "source_url": "https://efriarc.pt/wp-content/uploads/2022/09/IIR_Cold-Chain-Technology-Brief-Vaccines.pdf",
    },
    "nylon_block": {
        "id": "nylon_block",
        "name": "Solid Nylon Block Buffer (CAS Study — τ = 31.83 min)",
        "tau_minutes": 31.83,
        "source_url": "https://dataloggerinc.com/resource-article/thermal-buffer-effective/",
    },
    "glass_beads": {
        "id": "glass_beads",
        "name": "60 mL Glass Beads Buffer (CAS Study — τ = 32.38 min)",
        "tau_minutes": 32.38,
        "source_url": "https://dataloggerinc.com/resource-article/thermal-buffer-effective/",
    },
    "glycol_bottle": {
        "id": "glycol_bottle",
        "name": "60 mL Glycol Bottle Buffer (CDC/NIST Standard — τ = 39.71 min)",
        "tau_minutes": 39.71,
        "source_url": "https://dataloggerinc.com/resource-article/thermal-buffer-effective/",
    },
}

def celsius_to_kelvin(temp_c: float) -> float:
    return float(temp_c) + 273.15

def kelvin_to_celsius(temp_k: float) -> float:
    return float(temp_k) - 273.15

VVM_SPECS: Dict[str, Dict[str, Any]] = {
    "VVM2": {
        "id": "VVM2",
        "name": "VVM2 (Least Stable — e.g., Oral Polio Vaccine OPV)",
        "stability_class": "Least Stable",
        "t1_c": 37.0,
        "days_t1": 2.0,
        "t2_c": 5.0,
        "days_t2": 225.0,
        "days_5c_nominal": 225.0,
        "source_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC5736983/",
    },
    "VVM7": {
        "id": "VVM7",
        "name": "VVM7 (Moderate Stability — e.g., IPV, MMR, Measles)",
        "stability_class": "Moderate Stability",
        "t1_c": 37.0,
        "days_t1": 7.0,
        "t2_c": 25.0,
        "days_t2": 45.0,
        "days_5c_nominal": 830.0,
        "source_url": "https://extranet.who.int/prequal/key-resources/documents/pqs-performance-specification-e006in054-vaccine-vial-monitor",
    },
    "VVM14": {
        "id": "VVM14",
        "name": "VVM14 (Medium Stability — e.g., DTP, Pentavalent, Rotavirus)",
        "stability_class": "Medium Stability",
        "t1_c": 37.0,
        "days_t1": 14.0,
        "t2_c": 25.0,
        "days_t2": 90.0,
        "days_5c_nominal": 1660.0,
        "source_url": "https://extranet.who.int/prequal/key-resources/documents/pqs-performance-specification-e006in054-vaccine-vial-monitor",
    },
    "VVM30": {
        "id": "VVM30",
        "name": "VVM30 (High Stability — e.g., Hepatitis B, HPV, MenAfriVac)",
        "stability_class": "High Stability",
        "t1_c": 37.0,
        "days_t1": 30.0,
        "t2_c": 25.0,
        "days_t2": 193.0,
        "days_5c_nominal": 3560.0,
        "source_url": "https://extranet.who.int/prequal/key-resources/documents/pqs-performance-specification-e006in054-vaccine-vial-monitor",
    },
}

PRODUCT_CATALOG: Dict[str, Dict[str, Any]] = {
    "pentavalent_vvm14": {
        "id": "pentavalent_vvm14",
        "name": "Pentavalent Vaccine (DTP-HepB-Hib) Liquid Adsorbed",
        "regime": "REFRIGERATED_2_8",
        "min_c": 2.0,
        "max_c": 8.0,
        "ref_c": 5.0,
        "usp_excursion_max_c": 15.0,
        "usp_excursion_max_hours": 24.0,
        "mkt_limit_c": 8.0,
        "vvm_type": "VVM14",
        "ea_kj_mol": 119.2,
        "freeze_sensitive": True,
        "aluminum_adjuvant": True,
        "freeze_threshold_c": 0.0,
        "shelf_life_days_ref": 1095.0,
        "description": "Liquid aluminum-adjuvanted vaccine; freeze-sensitive (requires WHO Shake Test if exposed <= 0°C) with VVM14 heat stability.",
    },
    "opv_vvm2": {
        "id": "opv_vvm2",
        "name": "Oral Polio Vaccine (bOPV) — VVM2 Heat-Sensitive",
        "regime": "REFRIGERATED_2_8",
        "min_c": 2.0,
        "max_c": 8.0,
        "ref_c": 5.0,
        "usp_excursion_max_c": 15.0,
        "usp_excursion_max_hours": 24.0,
        "mkt_limit_c": 8.0,
        "vvm_type": "VVM2",
        "ea_kj_mol": 105.7,
        "freeze_sensitive": False,
        "aluminum_adjuvant": False,
        "freeze_threshold_c": -25.0,
        "shelf_life_days_ref": 225.0,
        "description": "Live attenuated viral vaccine; freeze-tolerant but rapidly degrades under heat (48h endpoint at 37°C).",
    },
    "mmr_vvm7": {
        "id": "mmr_vvm7",
        "name": "Measles-Mumps-Rubella (MMR) Lyophilized — VVM7",
        "regime": "REFRIGERATED_2_8",
        "min_c": 2.0,
        "max_c": 8.0,
        "ref_c": 5.0,
        "usp_excursion_max_c": 15.0,
        "usp_excursion_max_hours": 24.0,
        "mkt_limit_c": 8.0,
        "vvm_type": "VVM7",
        "ea_kj_mol": 119.2,
        "freeze_sensitive": False,
        "aluminum_adjuvant": False,
        "freeze_threshold_c": -20.0,
        "shelf_life_days_ref": 730.0,
        "description": "Lyophilized viral vaccine (VVM7); dry cake is not damaged by sub-zero temperatures prior to reconstitution.",
    },
    "hepb_hpv_vvm30": {
        "id": "hepb_hpv_vvm30",
        "name": "Hepatitis B / HPV Recombinant Adjuvanted — VVM30",
        "regime": "REFRIGERATED_2_8",
        "min_c": 2.0,
        "max_c": 8.0,
        "ref_c": 5.0,
        "usp_excursion_max_c": 15.0,
        "usp_excursion_max_hours": 24.0,
        "mkt_limit_c": 8.0,
        "vvm_type": "VVM30",
        "ea_kj_mol": 119.2,
        "freeze_sensitive": True,
        "aluminum_adjuvant": True,
        "freeze_threshold_c": 0.0,
        "shelf_life_days_ref": 1460.0,
        "description": "High heat stability (VVM30: 30 days at 37°C), but aluminum adjuvant flocculates irreversibly upon freezing (<= 0°C).",
    },
    "meningococcal_ctc_vvm30": {
        "id": "meningococcal_ctc_vvm30",
        "name": "Meningococcal Conjugate (MenAfriVac / NmCV-5) — WHO CTC / ECTC [≤40°C for ≤4d]",
        "regime": "WHO_CTC_40C",
        "min_c": 2.0,
        "max_c": 8.0,
        "ref_c": 5.0,
        "usp_excursion_max_c": 40.0,
        "usp_excursion_max_hours": 96.0,
        "mkt_limit_c": 40.0,
        "vvm_type": "VVM30",
        "ea_kj_mol": 119.2,
        "freeze_sensitive": False,
        "aluminum_adjuvant": False,
        "freeze_threshold_c": -20.0,
        "shelf_life_days_ref": 1460.0,
        "description": "WHO Controlled Temperature Chain (CTC / ECTC) prequalified vaccine allowing single field excursion up to +40.0°C for up to 4 days (96h) prior to administration (PMC7915947).",
    },
    "mab_biologic_usp": {
        "id": "mab_biologic_usp",
        "name": "Monoclonal Antibody (mAb IgG1) Refrigerated Biologic",
        "regime": "REFRIGERATED_2_8",
        "min_c": 2.0,
        "max_c": 8.0,
        "ref_c": 5.0,
        "usp_excursion_max_c": 15.0,
        "usp_excursion_max_hours": 24.0,
        "mkt_limit_c": 8.0,
        "vvm_type": "VVM14",
        "ea_kj_mol": 83.144,
        "freeze_sensitive": True,
        "aluminum_adjuvant": False,
        "freeze_threshold_c": 0.0,
        "shelf_life_days_ref": 730.0,
        "description": "Therapeutic IgG1 biologic governed by USP <1079.2> (Ea = 83.144 kJ/mol); sub-zero freezing causes protein aggregation/denaturation.",
    },
    "crt_oral_solid_usp": {
        "id": "crt_oral_solid_usp",
        "name": "Controlled Room Temperature (CRT) Oral Solid Dosage (USP <659>)",
        "regime": "CRT_20_25",
        "min_c": 20.0,
        "max_c": 25.0,
        "ref_c": 25.0,
        "usp_excursion_max_c": 40.0,
        "usp_excursion_max_hours": 24.0,
        "mkt_limit_c": 25.0,
        "vvm_type": "VVM30",
        "ea_kj_mol": 83.144,
        "freeze_sensitive": False,
        "aluminum_adjuvant": False,
        "freeze_threshold_c": -10.0,
        "shelf_life_days_ref": 1095.0,
        "description": "USP <659> Controlled Room Temperature (20–25°C, allowable excursion 15–30°C, transient spike <= 40°C for <= 24h if MKT <= 25.0°C).",
    },
}


def apply_newton_cooling_buffer(
    timestamps_hours: List[float],
    air_temps_c: List[float],
    tau_minutes: float = 0.0,
) -> List[float]:
    """
    Computes product/vial internal temperatures from raw air logger temperatures
    using Newton's Law of Cooling:
        dT_vial / dt = (T_air(t) - T_vial(t)) / tau
    For discrete step dt_hours and time constant tau_hours = tau_minutes / 60:
        T_vial[i] = T_vial[i-1] + (1 - exp(-dt_hours / tau_hours)) * (T_air[i] - T_vial[i-1])
    """
    if not air_temps_c:
        return []
    if tau_minutes <= 1e-6:
        return [round(float(t), 3) for t in air_temps_c]

    tau_hours = float(tau_minutes) / 60.0
    vial_temps: List[float] = [float(air_temps_c[0])]
    for i in range(1, len(air_temps_c)):
        dt_h = max(timestamps_hours[i] - timestamps_hours[i - 1], 1e-5)
        alpha = 1.0 - math.exp(-dt_h / tau_hours)
        t_next = vial_temps[-1] + alpha * (float(air_temps_c[i]) - vial_temps[-1])
        vial_temps.append(round(t_next, 3))
    return vial_temps


def solve_vvm_arrhenius_params(vvm_type: str) -> Tuple[float, float, float]:
    spec = VVM_SPECS.get(vvm_type, VVM_SPECS["VVM14"])
    t1_k = celsius_to_kelvin(spec["t1_c"])
    t2_k = celsius_to_kelvin(spec["t2_c"])
    l1 = float(spec["days_t1"])
    l2 = float(spec["days_t2"])
    b_kelvin = math.log(l2 / l1) / ((1.0 / t2_k) - (1.0 / t1_k))
    ea_kj = (b_kelvin * R_GAS_CONSTANT) / 1000.0
    t_5c_k = celsius_to_kelvin(5.0)
    days_5c = l1 * math.exp(b_kelvin * ((1.0 / t_5c_k) - (1.0 / t1_k)))
    return b_kelvin, ea_kj, days_5c


def vvm_endpoint_days_at_temp(temp_c: float, vvm_type: str = "VVM14") -> float:
    spec = VVM_SPECS.get(vvm_type, VVM_SPECS["VVM14"])
    b_kelvin, _, _ = solve_vvm_arrhenius_params(vvm_type)
    t1_k = celsius_to_kelvin(spec["t1_c"])
    t_k = max(celsius_to_kelvin(temp_c), 200.0)
    return float(spec["days_t1"]) * math.exp(b_kelvin * ((1.0 / t_k) - (1.0 / t1_k)))


def calculate_mkt(
    temps_c: List[float],
    durations_hours: Optional[List[float]] = None,
    ea_kj_mol: float = DEFAULT_USP_EA_KJ,
) -> float:
    if not temps_c:
        raise ValueError("Temperature series cannot be empty.")
    if ea_kj_mol <= 0:
        raise ValueError("Activation energy must be positive.")

    n = len(temps_c)
    if durations_hours is None:
        weights = [1.0] * n
    else:
        if len(durations_hours) != n:
            raise ValueError("durations_hours must match length of temps_c")
        weights = [max(float(w), 1e-9) for w in durations_hours]

    total_weight = sum(weights)
    dh_over_r = (ea_kj_mol * 1000.0) / R_GAS_CONSTANT
    exponents = [-dh_over_r / celsius_to_kelvin(t) for t in temps_c]
    max_exp = max(exponents)
    weighted_sum = sum(
        w * math.exp(exp_val - max_exp)
        for w, exp_val in zip(weights, exponents)
    )
    ln_mean_boltzmann = max_exp + math.log(weighted_sum / total_weight)
    mkt_kelvin = -dh_over_r / ln_mean_boltzmann
    return kelvin_to_celsius(mkt_kelvin)


def calculate_rolling_24h_mkt(
    timestamps_hours: List[float],
    temps_c: List[float],
    durations_hours: List[float],
    ea_kj_mol: float = DEFAULT_USP_EA_KJ,
    window_hours: float = 24.0,
) -> Tuple[List[float], float]:
    n = len(temps_c)
    if n == 0:
        return [], 0.0
    rolling_series: List[float] = []
    for i in range(n):
        t_end = timestamps_hours[i]
        t_start = max(0.0, t_end - window_hours)
        win_temps = []
        win_durs = []
        for j in range(i + 1):
            if timestamps_hours[j] >= t_start:
                win_temps.append(temps_c[j])
                win_durs.append(durations_hours[j])
        if not win_temps:
            win_temps = [temps_c[i]]
            win_durs = [durations_hours[i]]
        mkt_val = calculate_mkt(win_temps, win_durs, ea_kj_mol=ea_kj_mol)
        rolling_series.append(mkt_val)
    return rolling_series, max(rolling_series)


def compute_sha256_manifest(payload: Dict[str, Any]) -> str:
    """Computes a canonical deterministic SHA-256 hex digest for 21 CFR Part 11 audit integrity."""
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def evaluate_telemetry_series(
    timestamps_hours: List[float],
    temps_c: List[float],
    product_id: str = "pentavalent_vvm14",
    custom_ea_kj_mol: Optional[float] = None,
    initial_vvm_used_pct: float = 0.0,
    tau_minutes: float = 0.0,
) -> Dict[str, Any]:
    if len(timestamps_hours) != len(temps_c) or len(temps_c) == 0:
        raise ValueError("Invalid or empty telemetry series.")

    prod = dict(PRODUCT_CATALOG.get(product_id, PRODUCT_CATALOG["pentavalent_vvm14"]))
    ea_kj = float(custom_ea_kj_mol) if custom_ea_kj_mol is not None else float(prod["ea_kj_mol"])
    vvm_type = prod["vvm_type"]

    n = len(temps_c)
    # Trapezoidal / midpoint interval weighting so sum(durations_hours) == (t[-1] - t[0]) for n >= 2
    durations_hours: List[float] = []
    if n == 1:
        durations_hours = [1.0]
    else:
        for i in range(n):
            if i == 0:
                dt = 0.5 * max(timestamps_hours[1] - timestamps_hours[0], 1e-4)
            elif i == n - 1:
                dt = 0.5 * max(timestamps_hours[n - 1] - timestamps_hours[n - 2], 1e-4)
            else:
                dt = 0.5 * max(timestamps_hours[i + 1] - timestamps_hours[i - 1], 1e-4)
            durations_hours.append(dt)

    # Apply Newton's Law of Cooling thermal buffer if tau_minutes > 0
    effective_temps_c = apply_newton_cooling_buffer(timestamps_hours, temps_c, tau_minutes=tau_minutes)
    raw_mkt_usp = calculate_mkt(temps_c, durations_hours, ea_kj_mol=DEFAULT_USP_EA_KJ)

    total_hours = sum(durations_hours)
    arith_mean = sum(t * dt for t, dt in zip(effective_temps_c, durations_hours)) / total_hours
    min_temp = min(effective_temps_c)
    max_temp = max(effective_temps_c)
    raw_min_temp = min(temps_c)
    raw_max_temp = max(temps_c)

    mkt_usp_default = calculate_mkt(effective_temps_c, durations_hours, ea_kj_mol=DEFAULT_USP_EA_KJ)
    mkt_product = calculate_mkt(effective_temps_c, durations_hours, ea_kj_mol=ea_kj)
    rolling_24h_series, max_24h_mkt = calculate_rolling_24h_mkt(
        timestamps_hours, effective_temps_c, durations_hours, ea_kj_mol=DEFAULT_USP_EA_KJ
    )

    high_excursion_hours = sum(
        dt for t, dt in zip(effective_temps_c, durations_hours) if t > prod["max_c"]
    )
    severe_high_hours = sum(
        dt for t, dt in zip(effective_temps_c, durations_hours) if t > prod["usp_excursion_max_c"]
    )
    freeze_excursion_hours = sum(
        dt for t, dt in zip(effective_temps_c, durations_hours) if t <= prod["freeze_threshold_c"]
    )
    low_excursion_hours = sum(
        dt for t, dt in zip(effective_temps_c, durations_hours)
        if t < prod["min_c"] and t > prod["freeze_threshold_c"]
    )

    b_vvm, vvm_ea_kj, vvm_days_5c = solve_vvm_arrhenius_params(vvm_type)
    dh_over_r_prod = (ea_kj * 1000.0) / R_GAS_CONSTANT
    ref_temp_k = celsius_to_kelvin(prod["ref_c"])

    cumulative_vvm_pct = float(initial_vvm_used_pct)
    cumulative_vvm_series: List[float] = []
    equiv_ref_hours_series: List[float] = []
    total_equiv_ref_hours = 0.0

    for t_c, dt_h in zip(effective_temps_c, durations_hours):
        dt_days = dt_h / 24.0
        endpoint_days = vvm_endpoint_days_at_temp(t_c, vvm_type)
        step_vvm_pct = (dt_days / endpoint_days) * 100.0
        cumulative_vvm_pct += step_vvm_pct
        cumulative_vvm_series.append(round(cumulative_vvm_pct, 4))

        t_k = celsius_to_kelvin(t_c)
        accel_factor = math.exp(dh_over_r_prod * ((1.0 / ref_temp_k) - (1.0 / t_k)))
        step_equiv_hours = dt_h * accel_factor
        total_equiv_ref_hours += step_equiv_hours
        equiv_ref_hours_series.append(round(total_equiv_ref_hours / 24.0, 3))

    vvm_added_pct = cumulative_vvm_pct - float(initial_vvm_used_pct)
    equiv_ref_days_consumed = total_equiv_ref_hours / 24.0
    net_extra_shelf_days_lost = max(0.0, equiv_ref_days_consumed - (total_hours / 24.0))

    reasons: List[str] = []
    disposition = "RELEASE_FOR_USE"
    disposition_label = "RELEASE FOR USE (COMPLIANT)"
    severity = "PASS"

    if cumulative_vvm_pct >= 100.0:
        disposition = "REJECT_DISCARD"
        disposition_label = "REJECT / DISCARD — VVM ENDPOINT EXCEEDED"
        severity = "CRITICAL"
        reasons.append(
            f"Cumulative VVM heat exposure reached {cumulative_vvm_pct:.2f}% (>= 100% discard match-point per WHO PQS E006/IN05.4)."
        )

    if freeze_excursion_hours > 0 and prod["freeze_sensitive"]:
        if prod["aluminum_adjuvant"]:
            if disposition != "REJECT_DISCARD":
                disposition = "QUARANTINE_SHAKE_TEST"
                disposition_label = "QUARANTINE — WHO SHAKE TEST REQUIRED"
                severity = "WARNING_CRITICAL"
            reasons.append(
                f"Freeze-sensitive aluminum-adjuvanted product exposed to <= {prod['freeze_threshold_c']:.1f}°C for {freeze_excursion_hours:.2f} h (min {min_temp:.2f}°C). Perform WHO Shake Test against a frozen control vial before use."
            )
        else:
            disposition = "REJECT_DISCARD"
            disposition_label = "REJECT / DISCARD — FREEZE DENATURATION RISK"
            severity = "CRITICAL"
            reasons.append(
                f"Freeze-sensitive non-adjuvanted biologic exposed to <= {prod['freeze_threshold_c']:.1f}°C for {freeze_excursion_hours:.2f} h (min {min_temp:.2f}°C)."
            )

    if severe_high_hours > 0:
        if prod["regime"] == "REFRIGERATED_2_8":
            if disposition == "RELEASE_FOR_USE":
                disposition = "QUARANTINE_MANUFACTURER_REVIEW"
                disposition_label = "QUARANTINE — EXCEEDS USP <1079.2> 15°C CEILING"
                severity = "WARNING_CRITICAL"
            reasons.append(
                f"Product temperature exceeded USP <1079.2> 15.0°C ceiling for {severe_high_hours:.2f} h (peak {max_temp:.2f}°C)."
            )
        elif prod["regime"] in ("CRT_20_25", "WHO_CTC_40C"):
            disposition = "REJECT_DISCARD"
            disposition_label = "REJECT / QUARANTINE — EXCEEDS 40.0°C CEILING"
            severity = "CRITICAL"
            reasons.append(
                f"Product temperature exceeded 40.0°C ceiling for {severe_high_hours:.2f} h (peak {max_temp:.2f}°C)."
            )

    if high_excursion_hours > prod["usp_excursion_max_hours"]:
        if disposition == "RELEASE_FOR_USE":
            disposition = "PRIORITY_USE_FIRST"
            disposition_label = f"USE FIRST / PRIORITY ISSUE (EXCURSION > {prod['usp_excursion_max_hours']:.0f}H)"
            severity = "ADVISORY"
        reasons.append(
            f"Cumulative time above {prod['max_c']:.1f}°C was {high_excursion_hours:.2f} h, exceeding the {prod['usp_excursion_max_hours']:.1f} h excursion window."
        )
    elif prod["regime"] == "WHO_CTC_40C" and high_excursion_hours > 0 and severe_high_hours == 0:
        if disposition == "RELEASE_FOR_USE":
            disposition = "PRIORITY_USE_FIRST"
            disposition_label = "CTC FIELD DEPLOYMENT COMPLIANT (≤ 40°C, ≤ 96H)"
            severity = "ADVISORY"
        reasons.append(
            f"WHO Controlled Temperature Chain (CTC) excursion of {high_excursion_hours:.1f} h above 8°C (peak {max_temp:.1f}°C <= 40.0°C) is within the 96.0 h (4-day) ECTC limit with VVM at {cumulative_vvm_pct:.2f}%."
        )

    if mkt_usp_default > prod["mkt_limit_c"] or max_24h_mkt > prod["mkt_limit_c"]:
        if disposition == "RELEASE_FOR_USE":
            disposition = "PRIORITY_USE_FIRST" if cumulative_vvm_pct < 80.0 else "QUARANTINE_MANUFACTURER_REVIEW"
            disposition_label = (
                "USE FIRST / PRIORITY ISSUE (MKT ELEVATED)"
                if cumulative_vvm_pct < 80.0
                else "QUARANTINE — MKT & VVM ELEVATED"
            )
            severity = "ADVISORY" if cumulative_vvm_pct < 80.0 else "WARNING_CRITICAL"
        reasons.append(
            f"USP <1079.2> MKT (Full: {mkt_usp_default:.2f}°C, Worst-24h: {max_24h_mkt:.2f}°C) exceeded the {prod['mkt_limit_c']:.1f}°C threshold."
        )

    if cumulative_vvm_pct >= 50.0 and disposition == "RELEASE_FOR_USE":
        disposition = "PRIORITY_USE_FIRST"
        disposition_label = "USE FIRST / PRIORITY DISPATCH (VVM >= 50%)"
        severity = "ADVISORY"
        reasons.append(
            f"VVM heat consumption is {cumulative_vvm_pct:.1f}% (inner square visibly darkened); issue first per WHO Multi-Dose Vial Policy."
        )

    if not reasons:
        reasons.append(
            f"All product temperatures and USP <1079.2> MKT ({mkt_usp_default:.2f}°C) remain within allowable stability parameters with {100.0 - cumulative_vvm_pct:.2f}% VVM budget remaining."
        )

    result = {
        "product": prod,
        "ea_kj_mol": round(ea_kj, 3),
        "tau_minutes": round(float(tau_minutes), 2),
        "vvm_arrhenius_ea_kj_mol": round(vvm_ea_kj, 3),
        "vvm_nominal_5c_days": round(vvm_days_5c, 1),
        "sample_count": n,
        "total_hours": round(total_hours, 2),
        "arithmetic_mean_c": round(arith_mean, 2),
        "min_temp_c": round(min_temp, 2),
        "max_temp_c": round(max_temp, 2),
        "raw_air_min_c": round(raw_min_temp, 2),
        "raw_air_max_c": round(raw_max_temp, 2),
        "raw_air_mkt_c": round(raw_mkt_usp, 2),
        "mkt_usp_default_c": round(mkt_usp_default, 2),
        "mkt_product_c": round(mkt_product, 2),
        "max_24h_mkt_c": round(max_24h_mkt, 2),
        "high_excursion_hours": round(high_excursion_hours, 2),
        "severe_high_hours": round(severe_high_hours, 2),
        "freeze_excursion_hours": round(freeze_excursion_hours, 2),
        "low_excursion_hours": round(low_excursion_hours, 2),
        "initial_vvm_used_pct": round(initial_vvm_used_pct, 2),
        "vvm_added_pct": round(vvm_added_pct, 3),
        "cumulative_vvm_pct": round(cumulative_vvm_pct, 3),
        "vvm_remaining_pct": round(max(0.0, 100.0 - cumulative_vvm_pct), 3),
        "equiv_ref_days_consumed": round(equiv_ref_days_consumed, 2),
        "net_extra_shelf_days_lost": round(net_extra_shelf_days_lost, 2),
        "disposition": disposition,
        "disposition_label": disposition_label,
        "severity": severity,
        "reasons": reasons,
        "effective_temps_c": effective_temps_c,
        "rolling_24h_mkt_series": [round(x, 2) for x in rolling_24h_series],
        "cumulative_vvm_series": cumulative_vvm_series,
        "equiv_ref_days_series": equiv_ref_hours_series,
    }
    result["sha256_manifest"] = compute_sha256_manifest({
        "product_id": product_id,
        "sample_count": n,
        "total_hours": result["total_hours"],
        "mkt_usp_default_c": result["mkt_usp_default_c"],
        "cumulative_vvm_pct": result["cumulative_vvm_pct"],
        "disposition": disposition,
    })
    return result
