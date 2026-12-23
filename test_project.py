import unittest

import numpy as np
import pandas as pd

from run import CP_COLD, CP_HOT, DRIFT_START, RATE, drift_alarm, forecast, fouling, make_plant, outlet_temps, u_clean


class TestExchanger(unittest.TestCase):
    def test_heat_lost_equals_heat_gained(self):
        hot, cold, duty = outlet_temps(50., 60., 180., 40., 400.)
        self.assertAlmostEqual(50 * CP_HOT * (180 - hot), duty)
        self.assertAlmostEqual(60 * CP_COLD * (cold - 40), duty)

    def test_known_fouling_is_recovered_without_noise(self):
        rf = 3e-4
        hot, cold, _ = outlet_temps(46., 63., 178., 41., 1 / (1 / u_clean(46., 63.) + rf))
        row = pd.DataFrame({"m_hot": [46.], "m_cold": [63.], "th_in": [178.], "th_out": [hot], "tc_in": [41.], "tc_out": [cold]})
        self.assertAlmostEqual(fouling(row)[0], rf, places=9)

    def test_forecast_on_exact_line(self):
        day = np.arange(30.)
        self.assertAlmostEqual(forecast(day, RATE * day, RATE * 100), 100)

    def test_drift_alarm_is_after_drift_starts(self):
        alarm, _ = drift_alarm(make_plant())
        self.assertGreaterEqual(alarm, DRIFT_START)
        self.assertLess(alarm, DRIFT_START + 40)


if __name__ == "__main__":
    unittest.main()
