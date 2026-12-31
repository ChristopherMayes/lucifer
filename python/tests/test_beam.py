"""lucifer.beam without the executable: what read_slices refuses.

    python -m pytest python/tests -q
"""
import h5py
import pytest

from lucifer.beam import read_slices


@pytest.mark.parametrize("wavelength", [None, 0.0])
def test_an_openpmd_dump_needs_a_wavelength(tmp_path, wavelength):
    """None, and the 0 of an input file that leaves field.lambda0 to the program."""
    path = tmp_path / "run-final.beam.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["openPMD"] = "2.0.0"
    with pytest.raises(ValueError, match="does not carry the wavelength"):
        read_slices(path, wavelength=wavelength)
