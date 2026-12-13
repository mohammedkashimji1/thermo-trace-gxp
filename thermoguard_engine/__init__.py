"""ThermoTrace GxP v2.0 — Biopharmaceutical Cold-Chain Excursion, Thermal Lag & Arrhenius Kinetics Engine."""
from .kinetics import (
    R_GAS_CONSTANT,
    DEFAULT_USP_EA_KJ,
    THERMAL_BUFFER_PRESETS,
    VVM_SPECS,
    PRODUCT_CATALOG,
    celsius_to_kelvin,
    kelvin_to_celsius,
    apply_newton_cooling_buffer,
    calculate_mkt,
    calculate_rolling_24h_mkt,
    solve_vvm_arrhenius_params,
    vvm_endpoint_days_at_temp,
    compute_sha256_manifest,
    evaluate_telemetry_series,
)
