"""Module E contract tests; mock external process boundary, no reference downloads."""
import json
import subprocess
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd
import pytest

from pipeline.execution import run_module_e_grn_pyscenic
from pipeline.gateways import evaluate_gateway_4_pyscenic


@pytest.fixture
def inputs(tmp_path):
    genes = ['STAT1', 'IRF7'] + [f'G{i}' for i in range(38)]
    expr = pd.DataFrame(np.random.default_rng(42).poisson(4, (12, 40)),
                        index=[f'C{i}' for i in range(12)], columns=genes)
    meta = pd.DataFrame({'condition': ['A'] * 6 + ['B'] * 6}, index=expr.index)
    cfg = {'paths': {'results_tables_dir': str(tmp_path / 'tables'), 'results_plots_dir': str(tmp_path / 'plots')},
           'grn_pyscenic': {'enable_external_pyscenic': True, 'num_workers': 2}}
    for key in ('tf_list_path', 'feather_db_path', 'motif_annotations_path'):
        p = tmp_path / key
        p.write_text('STAT1\nIRF7\n' if key == 'tf_list_path' else 'mock reference')
        cfg['grn_pyscenic'][key] = str(p)
    return expr, meta, cfg, str(tmp_path / 'logs')


def fake_cli(expr, fail=None, reverse_cells=False):
    def call(command, cwd, **kwargs):
        cwd = Path(cwd)
        stage = command[1] if command[0] == 'pyscenic' else ('preflight' if 'FeatherRankingDatabase' in command[2] else 'regulons')
        if stage == fail:
            return SimpleNamespace(returncode=7)
        if stage == 'preflight':
            assert set((cwd / 'candidate_tfs.txt').read_text().split()) == {'STAT1', 'IRF7'}
            (cwd / 'tfs.txt').write_text('STAT1\nIRF7\n')
            (cwd / 'preflight.json').write_text(json.dumps({'version':'0.12.1', 'python':'3.10.22', 'database_genes':27090, 'overlapping_genes':40, 'tfs':['STAT1','IRF7']}))
        elif stage == 'grn':
            pd.DataFrame({'TF':['STAT1'], 'target':['G1'], 'importance':[1.5]}).to_csv(cwd / 'adjacencies.csv', index=False)
        elif stage == 'ctx':
            pd.DataFrame([[4.0]], index=pd.MultiIndex.from_tuples([('STAT1','motif')], names=['TF','MotifID']), columns=pd.MultiIndex.from_tuples([('Enrichment','NES')])).to_csv(cwd / 'cisTarget_enrichment.csv')
        elif stage == 'regulons':
            (cwd / 'regulons.json').write_text(json.dumps([{'name':'STAT1(+)', 'genes':{'G1':1.,'G2':1.,'G3':1.}}]))
        elif stage == 'aucell':
            ids = list(expr.index)[::-1] if reverse_cells else expr.index
            pd.DataFrame({'STAT1(+)':np.linspace(0, 0.5, len(expr))}, index=ids).to_csv(cwd / 'aucell.csv', index_label='Cell')
        else:
            raise AssertionError(stage)
        return SimpleNamespace(returncode=0)
    return call



@contextmanager
def isolated_runner(side_effect=None):
    """Mock only the execution module's process boundary, not stdlib subprocess.run."""
    runner = Mock(side_effect=side_effect)
    local_subprocess = SimpleNamespace(run=runner, STDOUT=subprocess.STDOUT)
    with patch('pipeline.execution.subprocess', new=local_subprocess):
        yield runner


def test_external_cli_chain_and_gateway(inputs):
    expr, meta, cfg, logs = inputs
    with patch('pipeline.execution._pyscenic_command_prefix', return_value=[]), isolated_runner(fake_cli(expr)) as runner:
        subprocess.check_output(["uname", "-p"], text=True)
        summary, edges, auc = run_module_e_grn_pyscenic(expr, meta, cfg, logs_dir=logs)
    assert runner.call_count == 5
    assert summary['execution_mode'] == 'external_pyscenic_cli'
    assert summary['regulon_sizes'] == {'STAT1(+)':3}
    assert evaluate_gateway_4_pyscenic(summary, {}).status == 'PASS'
    assert auc.index.equals(expr.index)
    assert 'importance' in edges and 'spearman_importance' not in edges
    assert (Path(summary['run_directory']) / 'cisTarget_enrichment.csv').exists()
    assert json.loads((Path(cfg['paths']['results_tables_dir']) / 'grn_run_summary.json').read_text()) == summary


@pytest.mark.parametrize('stage', ['grn', 'ctx', 'aucell'])
def test_external_fail_never_falls_back(inputs, stage):
    expr, meta, cfg, logs = inputs
    with patch('pipeline.execution._pyscenic_command_prefix', return_value=[]), isolated_runner(fake_cli(expr, fail=stage)):
        with pytest.raises(RuntimeError, match=stage):
            run_module_e_grn_pyscenic(expr, meta, cfg, logs_dir=logs)
    manifest = json.loads((Path(cfg['paths']['results_tables_dir']) / 'grn_run_summary.json').read_text())
    assert manifest['status'] == 'FAIL' and manifest['execution_mode'] == 'none'
    assert evaluate_gateway_4_pyscenic(manifest, {}).status == 'FAIL'
    assert not (Path(cfg['paths']['results_tables_dir']) / 'regulon_auc_activity_matrix.csv').exists()


def test_external_wrong_cell_order(inputs):
    expr, meta, cfg, logs = inputs
    with patch('pipeline.execution._pyscenic_command_prefix', return_value=[]), isolated_runner(fake_cli(expr, reverse_cells=True)):
        with pytest.raises(ValueError, match='AUCell output'):
            run_module_e_grn_pyscenic(expr, meta, cfg, logs_dir=logs)


def test_missing_ref_and_nonhuman_fail(inputs):
    expr, meta, cfg, logs = inputs
    Path(cfg['grn_pyscenic']['tf_list_path']).unlink()
    with pytest.raises(FileNotFoundError):
        run_module_e_grn_pyscenic(expr, meta, cfg, logs_dir=logs)
    cfg['project'] = {'species':'Mus musculus'}
    with pytest.raises(ValueError, match='human'):
        run_module_e_grn_pyscenic(expr, meta, cfg, logs_dir=logs)


def test_demo_uses_real_builtin_tfs_and_warns(inputs):
    expr, meta, cfg, logs = inputs
    cfg['grn_pyscenic']['enable_external_pyscenic'] = False
    with isolated_runner() as runner:
        summary, edges, auc = run_module_e_grn_pyscenic(expr, meta, cfg, logs_dir=logs)
    runner.assert_not_called()
    assert set(edges.TF) == {'STAT1', 'IRF7'}
    assert evaluate_gateway_4_pyscenic(summary, {}).status == 'WARNING'
    assert evaluate_gateway_4_pyscenic(summary, {'gateway_4_pyscenic':{'allow_coexpression_regulon_fallback':False}}).status == 'FAIL'
    with pytest.raises(ValueError, match='No expressed built-in TFs'):
        run_module_e_grn_pyscenic(expr.drop(columns=['STAT1','IRF7']), meta, cfg, logs_dir=logs)


def test_gateway_rejects_label_only_and_small_regulons():
    summary = {'status':'COMPLETED','execution_mode':'external_pyscenic_cli','n_tfs_evaluated':2,'n_regulons_scored':1,'auc_matrix_shape':[12,1],'regulon_sizes':{'R':1}}
    gate = evaluate_gateway_4_pyscenic(summary, {})
    assert gate.status == 'FAIL'
    assert any('size' in e for e in gate.errors)
    assert any('command' in e for e in gate.errors)
