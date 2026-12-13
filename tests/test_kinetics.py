import math
import unittest
import sys
import os

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
from thermoguard_engine import (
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


class TestThermoTraceKinetics(unittest.TestCase):
    def test_01_kelvin_celsius_conversions(self):
        self.assertAlmostEqual(celsius_to_kelvin(0.0), 273.15, places=5)
        self.assertAlmostEqual(celsius_to_kelvin(25.0), 298.15, places=5)
        self.assertAlmostEqual(kelvin_to_celsius(310.15), 37.0, places=5)

    def test_02_usp_mkt_casrai_worked_example(self):
        # CASRAI worked example: 5-day CRT log [20, 22, 25, 21, 19]°C
        # Arithmetic mean = 21.40°C, USP <1079.2> MKT ≈ 21.64°C
        temps = [20.0, 22.0, 25.0, 21.0, 19.0]
        mkt = calculate_mkt(temps, ea_kj_mol=DEFAULT_USP_EA_KJ)
        self.assertGreater(mkt, 21.40)
        self.assertAlmostEqual(mkt, 21.64, places=2)

    def test_03_constant_temperature_mkt_identity(self):
        for const_t in [-20.0, 2.0, 5.0, 8.0, 25.0, 37.0]:
            mkt = calculate_mkt([const_t] * 12, [2.0] * 12)
            self.assertAlmostEqual(mkt, const_t, places=6)

    def test_04_time_weighted_mkt_invariance(self):
        # 1 hour at 25°C and 3 hours at 5°C should equal [25, 5, 5, 5] at 1h each
        mkt_weighted = calculate_mkt([25.0, 5.0], durations_hours=[1.0, 3.0])
        mkt_uniform = calculate_mkt([25.0, 5.0, 5.0, 5.0], durations_hours=[1.0, 1.0, 1.0, 1.0])
        self.assertAlmostEqual(mkt_weighted, mkt_uniform, places=6)

    def test_05_vvm_arrhenius_anchor_points(self):
        # Verify exact WHO PQS E006/IN05.4 two-point anchors for VVM2, VVM7, VVM14, VVM30
        self.assertAlmostEqual(vvm_endpoint_days_at_temp(37.0, "VVM2"), 2.0, places=4)
        self.assertAlmostEqual(vvm_endpoint_days_at_temp(5.0, "VVM2"), 225.0, places=3)

        self.assertAlmostEqual(vvm_endpoint_days_at_temp(37.0, "VVM7"), 7.0, places=4)
        self.assertAlmostEqual(vvm_endpoint_days_at_temp(25.0, "VVM7"), 45.0, places=3)

        self.assertAlmostEqual(vvm_endpoint_days_at_temp(37.0, "VVM14"), 14.0, places=4)
        self.assertAlmostEqual(vvm_endpoint_days_at_temp(25.0, "VVM14"), 90.0, places=3)

        self.assertAlmostEqual(vvm_endpoint_days_at_temp(37.0, "VVM30"), 30.0, places=4)
        self.assertAlmostEqual(vvm_endpoint_days_at_temp(25.0, "VVM30"), 193.0, places=3)

    def test_06_goldwood_30day_5c_control_vvm_loss(self):
        # Goldwood & Diesburg (2018) PMC5736983 Table 2:
        # 30 days (720 hours) at constant 5°C consumes:
        # VVM2: 30 / 225 = 13.33% (using upper limit 225d)
        # VVM7: ~3.61%, VVM14: ~1.81%, VVM30: ~0.84%
        res_vvm2 = evaluate_telemetry_series([0.0, 720.0], [5.0, 5.0], product_id="opv_vvm2")
        self.assertAlmostEqual(res_vvm2["vvm_added_pct"], (30.0 / 225.0) * 100.0, places=2)

    def test_07_newton_cooling_thermal_buffer_damping(self):
        # 30-min spike from 4.4°C to 16.5°C should be damped significantly by a 39.71-min glycol buffer
        hours = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
        air_temps = [4.4, 4.5, 16.5, 14.8, 6.2, 4.8, 4.5]
        vial_glycol = apply_newton_cooling_buffer(hours, air_temps, tau_minutes=39.71)
        self.assertLess(max(vial_glycol), 13.0)
        self.assertGreater(max(vial_glycol), 8.0)

    def test_08_who_shake_test_freeze_trigger(self):
        # Sub-zero exposure (-1.8°C) on Pentavalent (aluminum adjuvant) must trigger QUARANTINE_SHAKE_TEST
        hours = [0.0, 1.0, 2.0, 3.0, 4.0]
        temps = [4.5, -0.8, -1.8, -0.5, 4.2]
        res_penta = evaluate_telemetry_series(hours, temps, product_id="pentavalent_vvm14")
        self.assertEqual(res_penta["disposition"], "QUARANTINE_SHAKE_TEST")
        self.assertGreater(res_penta["freeze_excursion_hours"], 0.0)

        # Same sub-zero profile on OPV (non-freeze-sensitive) should remain RELEASE_FOR_USE
        res_opv = evaluate_telemetry_series(hours, temps, product_id="opv_vvm2")
        self.assertEqual(res_opv["disposition"], "RELEASE_FOR_USE")

    def test_09_who_ctc_regime_compliance(self):
        # 72 hours at 37.5°C should REJECT OPV (VVM2 reaches >100% endpoint in 48h),
        # but comply under WHO CTC for Meningococcal Conjugate (meningococcal_ctc_vvm30 <= 40°C for <= 96h)
        hours = [0.0, 24.0, 48.0, 72.0]
        temps = [37.5, 37.5, 37.5, 37.5]
        res_opv = evaluate_telemetry_series(hours, temps, product_id="opv_vvm2")
        self.assertEqual(res_opv["disposition"], "REJECT_DISCARD")
        self.assertGreater(res_opv["cumulative_vvm_pct"], 100.0)

        res_ctc = evaluate_telemetry_series(hours, temps, product_id="meningococcal_ctc_vvm30")
        self.assertIn(res_ctc["disposition"], ("PRIORITY_USE_FIRST", "RELEASE_FOR_USE"))
        self.assertLess(res_ctc["cumulative_vvm_pct"], 20.0)

    def test_10_sha256_manifest_determinism_and_input_validation(self):
        h1 = compute_sha256_manifest({"a": 1, "b": 2})
        h2 = compute_sha256_manifest({"b": 2, "a": 1})
        self.assertEqual(h1, h2)
        self.assertEqual(len(h1), 64)

        with self.assertRaises(ValueError):
            calculate_mkt([])
        with self.assertRaises(ValueError):
            calculate_mkt([5.0, 6.0], ea_kj_mol=-10.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
