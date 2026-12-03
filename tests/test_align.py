import pytest

import pandas as pd
import datamol as dm
from rdkit.Chem import rdDepictor


def test_template_align():
    data: pd.DataFrame = dm.cdk2(as_df=True)  # type: ignore
    data = data.iloc[:6].copy()  # type: ignore

    template = data.iloc[0]["mol"]
    data["aligned_mol"] = data["mol"].apply(lambda x: dm.align.template_align(x, template=template))
    assert bool(data["aligned_mol"].apply(lambda x: isinstance(x, dm.Mol)).all()) is True

    template = data.iloc[0]["smiles"]
    data["aligned_mol"] = data["smiles"].apply(
        lambda x: dm.align.template_align(x, template=template)
    )
    assert bool(data["aligned_mol"].apply(lambda x: isinstance(x, dm.Mol)).all()) is True

    template = data.iloc[0]["mol"]
    data["aligned_mol"] = data["mol"].apply(
        lambda x: dm.align.template_align(x, template=template, auto_select_coord_gen=True)
    )
    assert bool(data["aligned_mol"].apply(lambda x: isinstance(x, dm.Mol)).all()) is True

    template = data.iloc[0]["mol"]
    data["aligned_mol"] = data["mol"].apply(
        lambda x: dm.align.template_align(x, template=template, use_depiction=False)
    )
    assert bool(data["aligned_mol"].apply(lambda x: isinstance(x, dm.Mol)).all()) is True

    template = None
    data["aligned_mol"] = data["mol"].apply(lambda x: dm.align.template_align(x, template=template))
    assert bool(data["aligned_mol"].apply(lambda x: isinstance(x, dm.Mol)).all()) is True

    template = None
    data["aligned_mol"] = data["mol"].apply(
        lambda x: dm.align.template_align(x, template=template, copy=False)
    )
    assert bool(data["aligned_mol"].apply(lambda x: isinstance(x, dm.Mol)).all()) is True

    assert dm.align.template_align(None) is None


@pytest.mark.parametrize("use_depiction", [True, False])
def test_template_align_updates_input_in_place(use_depiction):
    mol = dm.align.compute_2d_coords(dm.to_mol("CCCO"))
    template = dm.to_mol("CCO")

    aligned = dm.align.template_align(
        mol, template=template, copy=False, use_depiction=use_depiction
    )

    assert aligned is mol
    assert mol.GetNumConformers() == 1
    assert template.GetNumConformers() == 0


@pytest.mark.parametrize(
    "use_depiction,initial_preference",
    [(True, False), (False, True)],
)
def test_template_align_restores_coordgen_preference(use_depiction, initial_preference):
    original_preference = rdDepictor.GetPreferCoordGen()
    rdDepictor.SetPreferCoordGen(initial_preference)
    try:
        dm.align.template_align(
            "CCc1ccccc1",
            template="c1ccccc1",
            use_depiction=use_depiction,
            auto_select_coord_gen=True,
        )
        assert rdDepictor.GetPreferCoordGen() is initial_preference
    finally:
        rdDepictor.SetPreferCoordGen(original_preference)


def test_auto_align_many():
    data: pd.DataFrame = dm.solubility(as_df=True)  # type: ignore
    data = data.iloc[:16].copy()  # type: ignore

    excepted_cluster_size = [8, 6, 5, 6, 6]

    for i, partition_method in enumerate(
        [
            "cluster",
            "scaffold",
            "anongraph-scaffold",
            "anon-scaffold",
            "strip-scaffold",
        ]
    ):
        print(partition_method)

        data["aligned_mol"] = dm.align.auto_align_many(
            data["mol"],
            partition_method=partition_method,
        )

        props = data["aligned_mol"].apply(lambda x: pd.Series(x.GetPropsAsDict()))

        assert "dm.auto_align_many.cluster_id" in props.columns
        assert "dm.auto_align_many.core" in props.columns
        assert props["dm.auto_align_many.cluster_id"].dtype.name == "int64"
        assert pd.api.types.is_string_dtype(props["dm.auto_align_many.core"])

        assert props["dm.auto_align_many.cluster_id"].unique().shape[0] == excepted_cluster_size[i]

    with pytest.raises(ValueError):
        dm.align.auto_align_many(data["mol"], partition_method="invalid")
