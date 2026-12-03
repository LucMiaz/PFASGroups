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


def test_telomer_methyl_counts_terminal_carbon_as_spacer():
    """Group 88: the terminal CH3 (or CH2-X) counts in n_spacer, like every CH2 before it."""
    from PFASGroups import parse_smiles

    def spacers(smiles):
        res = parse_smiles(smiles)
        return {m['id']: [c['n_spacer'] for c in m['components']]
                for m in res[0]['matches'] if 'components' in m}

    assert spacers('CCC(F)(F)C(F)(F)C(F)(F)F')[88] == [2]
    assert spacers('CCCC(F)(F)C(F)(F)C(F)(F)F')[88] == [3]
    # chain longer than the former max_dist_from_comp of 16
    assert spacers('CCCCCCCCCCCCCCCCCCCCC(F)(F)C(F)(F)C(F)(F)F')[88] == [20]
    # n:2 alcohol: groups 78 and 88 agree, so the aggregate has one component
    s = spacers('OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F')
    assert s[78] == [2] and s[88] == [2] and s[119] == [2]
    # CH2 chain between two perfluoroalkyl chains
    assert spacers('FC(F)(F)C(F)(F)CCCCC(F)(F)C(F)(F)F')[88] == [4, 4]
    # a methyl directly on the chain is not a telomer methyl
    assert 88 not in spacers('CC(F)(F)C(F)(F)C(F)(F)F')
