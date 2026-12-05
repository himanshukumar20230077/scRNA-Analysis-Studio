from pathlib import Path
import yaml
import pytest
from pipeline.lab_options import apply_options
ROOT=Path(__file__).resolve().parents[1]
def base():
    return yaml.safe_load((ROOT/'configs/default.yaml').read_text()),yaml.safe_load((ROOT/'configs/thresholds.yaml').read_text())
def test_options_propagate():
    c,t=base();r={'mode':'Count matrix','module_options':{'Preprocessing':{'min_genes_per_cell':300},'Scanpy':{'n_top_genes':1500,'clustering_resolution':.8},'DE':{'fdr_threshold':.02,'log2fc_threshold':1.,'enable_population_de':True},'GRN':{'external_requested':True,'num_workers':2},'Pathways':{'permutation_num':2000,'activity_method':'ulm','fdr_threshold':.05}}}
    apply_options(c,t,r)
    assert t['gateway_2_scanpy_qc']['min_genes_per_cell']==300
    assert c['scanpy_analysis']['n_top_genes']==1500 and c['scanpy_analysis']['clustering_resolution']==.8
    assert c['differential_expression']['enable_population_de'] and t['gateway_3_differential_expression']['fdr_significance_cutoff']==.02
    assert r['grn'] and c['grn_pyscenic']['num_workers']==2
    assert c['pathway_analysis']['activity_method']=='ulm' and t['gateway_5_pathway']['fdr_cutoff']==.05
@pytest.mark.parametrize('opts',[{'Scanpy':{'n_pcs':0}},{'Preprocessing':{'min_genes_per_cell':500,'max_genes_per_cell':200}},{'Pathways':{'min_pathway_size':100,'max_pathway_size':10}},{'DE':{'fdr_threshold':float('nan')}},{'GRN':{'external_requested':True}},{'Scanpy':{'n_top_genes':3.5}},{'Pathways':{'gene_set_library':'local_gmt','gene_set_path':'/nonexistent.gmt'}}])
def test_bad_settings_rejected(opts):
    c,t=base()
    with pytest.raises(ValueError):apply_options(c,t,{'mode':'Demo','module_options':opts})
def test_local_resource(tmp_path):
    p=tmp_path/'test.gmt';p.write_text('test\tdescription\tA\tB\tC\n');c,t=base();apply_options(c,t,{'mode':'Count matrix','module_options':{'Pathways':{'gene_set_library':'local_gmt','gene_set_path':str(p),'gene_set_version':'test release'}}})
    assert c['pathway_analysis']['gene_set_species']=='Homo sapiens' and c['pathway_analysis']['gene_set_path']==str(p)
