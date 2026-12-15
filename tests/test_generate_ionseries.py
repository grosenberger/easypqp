import numpy as np
import pyopenms as po
import pytest

from easypqp.convert import generate_ionseries, psm_df, psm_df_mgf


def test_modified_peptide_ions():
    ions, masses = generate_ionseries(".(UniMod:1)ADQLTEEQIAEFK", 2)
    assert len(ions) == len(masses) > 0
    assert len(np.unique(masses)) == len(masses)
    assert np.isfinite(masses).all()
    assert (masses > 0).all()
    assert all(ion.endswith(("^1", "^2")) for ion in ions)


@pytest.mark.parametrize("annotate", [psm_df, psm_df_mgf])
def test_precursor_mass_with_native_string(annotate):
    sequence, charge, scan = "PEPTIDE", 2, 1
    ions, masses = generate_ionseries(sequence, charge)
    spectrum = (masses[:3].copy(), np.array([10.0, 50.0, 100.0]))
    if annotate is psm_df_mgf:
        spectrum = np.column_stack(spectrum)
    result = annotate(
        {scan: spectrum}, {sequence: {charge: (ions, masses)}},
        10, scan, sequence, charge,
    )
    expected = po.AASequence.fromString(sequence).getMonoWeight(
        po.Residue.ResidueType.Full, charge
    ) / charge
    assert result[0] == 3
    assert result[5] == pytest.approx(expected)
