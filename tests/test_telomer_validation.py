from pathlib import Path

import pytest
from rdkit import Chem

from HalogenGroups import parse_smiles


def test_telomer_validation_sdf():
    sdf_path = Path('benchmark/data/PubChem_fluorotelomers.sdf')
    if not sdf_path.exists():
        pytest.skip("Telomer SDF not available")

    supplier = Chem.SDMolSupplier(str(sdf_path))
    mols = [mol for mol in supplier if mol is not None]
    assert mols

    smiles = Chem.MolToSmiles(mols[0])
    result = parse_smiles(smiles)
    assert result


def test_telomer_aggregate_ignores_oecd_telomer_alcohols():
    """Group 119 must take its n_spacer from the telomer groups, not from group 2."""
    from PFASGroups import parse_smiles
    # 1H,1H-alcohol: one CH2 between the perfluoroalkyl chain and the OH
    res = parse_smiles('OCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F')
    spacers = {m['id']: [c['n_spacer'] for c in m['components']]
               for m in res[0]['matches'] if 'components' in m}
    assert spacers[78] == [1]
    assert spacers[119] == [1]
    # n:2 alcohol: no component with a spacer of 0 in the aggregate
    res = parse_smiles('OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F')
    spacers = {m['id']: [c['n_spacer'] for c in m['components']]
               for m in res[0]['matches'] if 'components' in m}
    assert 0 not in spacers[119]
