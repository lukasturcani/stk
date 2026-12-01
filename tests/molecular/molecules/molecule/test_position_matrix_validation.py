import numpy as np
import pytest
import vabene

import stk


@pytest.mark.parametrize(
    "bad_shape",
    [
        (3, 3),
        (1, 3),
        (2, 2),
        (6,),
    ],
)
def test_building_block_init_rejects_mismatched_position_matrix(
    bad_shape: tuple[int, ...],
) -> None:
    atoms = (stk.C(0), stk.H(1))
    bonds = (stk.Bond(atoms[0], atoms[1], 1),)
    position_matrix = np.zeros(bad_shape)

    with pytest.raises(ValueError, match="position_matrix"):
        stk.BuildingBlock.init(
            atoms=atoms,
            bonds=bonds,
            position_matrix=position_matrix,
        )


@pytest.mark.parametrize("bad_shape", [(3, 3), (1, 3), (2, 4)])
def test_molecule_init_rejects_mismatched_position_matrix(
    bad_shape: tuple[int, ...],
) -> None:
    atoms = (stk.C(0), stk.H(1))
    bonds = (stk.Bond(atoms[0], atoms[1], 1),)

    with pytest.raises(ValueError, match="position_matrix"):
        stk.Molecule(
            atoms=atoms,
            bonds=bonds,
            position_matrix=np.zeros(bad_shape),
        )


@pytest.mark.parametrize("bad_shape", [(3, 3), (1, 3), (2, 2)])
def test_constructed_molecule_init_rejects_mismatched_position_matrix(
    bad_shape: tuple[int, ...],
) -> None:
    atoms = (stk.C(0), stk.H(1))
    bonds = (stk.Bond(atoms[0], atoms[1], 1),)
    bb = stk.BuildingBlock.init(
        atoms=atoms,
        bonds=bonds,
        position_matrix=np.zeros((2, 3)),
    )
    atom_infos = tuple(
        stk.AtomInfo(
            atom=a,
            building_block_atom=a,
            building_block=bb,
            building_block_id=0,
        )
        for a in atoms
    )
    bond_infos = (stk.BondInfo(bonds[0], bb, 0),)

    with pytest.raises(ValueError, match="position_matrix"):
        stk.ConstructedMolecule.init(
            atoms=atoms,
            bonds=bonds,
            position_matrix=np.zeros(bad_shape),
            atom_infos=atom_infos,
            bond_infos=bond_infos,
            num_building_blocks={bb: 1},
        )


@pytest.mark.parametrize("bad_shape", [(3, 3), (1, 3), (2, 2)])
def test_with_position_matrix_rejects_mismatched_shape(
    bad_shape: tuple[int, ...],
) -> None:
    atoms = (stk.C(0), stk.H(1))
    bonds = (stk.Bond(atoms[0], atoms[1], 1),)
    bb = stk.BuildingBlock.init(
        atoms=atoms,
        bonds=bonds,
        position_matrix=np.zeros((2, 3)),
    )

    with pytest.raises(ValueError, match="position_matrix"):
        bb.with_position_matrix(np.zeros(bad_shape))


@pytest.mark.parametrize("bad_shape", [(2, 3), (7, 3), (5, 2)])
def test_building_block_smiles_rejects_mismatched_position_matrix(
    bad_shape: tuple[int, ...],
) -> None:
    # Methane with explicit hydrogens has 5 atoms.
    with pytest.raises(ValueError, match="position_matrix"):
        stk.BuildingBlock("C", position_matrix=np.zeros(bad_shape))


@pytest.mark.parametrize("bad_shape", [(2, 3), (7, 3), (5, 2)])
def test_building_block_vabene_rejects_mismatched_position_matrix(
    bad_shape: tuple[int, ...],
) -> None:
    vabene_mol = vabene.Molecule(
        atoms=(vabene.Atom(6, 0, 4),),
        bonds=(),
    )
    with pytest.raises(ValueError, match="position_matrix"):
        stk.BuildingBlock.init_from_vabene_molecule(
            molecule=vabene_mol,
            position_matrix=np.zeros(bad_shape),
        )
