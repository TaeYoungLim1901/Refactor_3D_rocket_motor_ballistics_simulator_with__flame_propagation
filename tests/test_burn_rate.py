import numpy as np

from rocket_sim import burn_rate


def test_scalar_input_unchanged():
    assert burn_rate.burn_rate_m_per_s(2.0e6) > 0.0
    assert burn_rate.burn_rate_m_per_s(-5.0) == 0.0  # negative clamps to 0


def test_array_input_matches_elementwise_scalar_reference():
    pc_values = np.array([-1.0e6, 0.0, 1.0e6, 2.5e6, 5.0e6])
    result = burn_rate.burn_rate_m_per_s(pc_values)
    expected = np.array([burn_rate.burn_rate_m_per_s(float(v)) for v in pc_values])
    assert np.allclose(result, expected)
    assert np.all(result >= 0.0)
