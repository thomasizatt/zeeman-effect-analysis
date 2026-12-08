import numpy as np
from zeeman.splitting import wavelength_shift
from zeeman.calibration import saturation


def test_saturation_is_zero_field_offset_at_zero_current():
    assert saturation(0, 0.006, 0.75, 0.14) == 0.006


def test_wavelength_shift_returns_finite_value_and_derivatives():
    result = wavelength_shift(1.5, 1.4)
    assert len(result) == 4
    assert np.all(np.isfinite(result))


def test_wavelength_shift_is_zero_for_equal_angles():
    delta, *_ = wavelength_shift(1.4, 1.4)
    assert abs(delta) < 1e-20
