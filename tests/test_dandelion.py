"""Yescape.Dandelion (Yescape.Dand) integration tests."""
import pytest

import Yescape
from Yescape.Dandelion import Dand, Dandelion


def test_dandelion_write_mode_all(tmp_path):
    job = Dand(
        stage='all',
        smiles=['C=CC=C.C=C', 'C=CC=C.C=CC=O'],
        max_workers=8,
        orca_command='/opt/orca/orca',
        workdir=tmp_path,
        mode='write',
        command='/opt/conda/envs/dand/bin/python',
    )
    script = job.execute()
    assert script == tmp_path / 'run_dand.sh'
    assert (tmp_path / 'smiles.txt').read_text().splitlines() == ['C=CC=C.C=C', 'C=CC=C.C=CC=O']
    text = script.read_text()
    assert 'prep -i smiles.txt -n 8' in text
    assert 'sample -i 0_reactants -n 8' in text
    assert 'refine -i . -n 8 --orca /opt/orca/orca' in text


def test_dandelion_callable_subpackage_and_invalid_stage(tmp_path):
    job = Yescape.Dandelion(stage='prep', smiles='C=C', workdir=tmp_path)
    assert isinstance(job, Dandelion)
    assert Yescape.Dand.__version__ == '0.7.4'
    with pytest.raises(ValueError):
        Dandelion(stage='invalid_stage', workdir=tmp_path)
