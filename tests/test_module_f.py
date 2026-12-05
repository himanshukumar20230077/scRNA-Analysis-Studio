"""Module F statistical and integration tests; real engines tested when installed."""
import importlib.util
import importlib.metadata
import json
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
import pytest
from scipy import stats
from pipeline.execution import exploratory_test, _pathway_ora, _pathway_gene_sets, run_module_f_pathway_analysis
from pipeline.gateways import evaluate_gateway_5_pathway


@pytest.fixture
def fixture(tmp_path):
    genes=[f"GENE_{i:03d}" for i in range(100)]
    cells=[f"CELL_{i:03d}" for i in range(12)]
    rng=np.random.default_rng(42)
    vals=rng.uniform(.1,1,(12,100)); vals[:6,:15]+=5; vals[6:,-15:]+=5
    expr=pd.DataFrame(vals,index=cells,columns=genes)
    meta=pd.DataFrame({"condition":["A"]*6+["B"]*6},index=cells)
    de=pd.DataFrame({"gene":genes,"log2fc":np.linspace(5,-5,100),
                     "pseudobulk_t_statistic":np.linspace(5,-5,100),"pval":.001,"padj":.01})
    sets={"UP_PATHWAY":genes[:15],"DOWN_PATHWAY":genes[-15:]}
    gmt=tmp_path/"fixture.gmt"
    gmt.write_text("\n".join("\t".join([k,"synthetic positive control",*v]) for k,v in sets.items())+"\n")
    cfg={"project":{"species":"Homo sapiens","random_seed":42},"paths":{"results_tables_dir":str(tmp_path/"tables"),"results_plots_dir":str(tmp_path/"plots")},
         "differential_expression":{"fdr_threshold":.05,"log2fc_threshold":.5},
         "pathway_analysis":{"method":"ora_and_preranked","activity_method":"zscore","gene_set_library":"local_gmt","gene_set_path":str(gmt),
          "gene_set_species":"Homo sapiens","gene_set_version":"synthetic-v1","min_pathway_size":5,"max_pathway_size":50,"permutation_num":200,"num_workers":2,"fdr_threshold":.1}}
    return de,expr,meta,cfg,str(tmp_path/"logs")


@pytest.fixture
def fake_engines(monkeypatch):
    calls=[]
    def prerank(**kw):
        calls.append(("gsea",kw))
        rows=[{"Term":k,"ES":1.,"NES":2.,"NOM p-val":.01,"FDR q-val":.02,"FWER p-val":.03,"Lead_genes":";".join(v)} for k,v in kw["gene_sets"].items()]
        return SimpleNamespace(res2d=pd.DataFrame(rows))
    def score(**kw):
        calls.append(("activity",kw))
        names=sorted(kw["net"].source.unique())
        scores=pd.DataFrame(1.,index=kw["data"].index[::-1],columns=names)
        return scores,scores*.05
    monkeypatch.setitem(sys.modules,"gseapy",SimpleNamespace(prerank=prerank))
    monkeypatch.setitem(sys.modules,"decoupler",SimpleNamespace(mt=SimpleNamespace(zscore=score,ulm=score)))
    original=importlib.metadata.version
    monkeypatch.setattr(importlib.metadata,"version",lambda x:{"gseapy":"1.3.2","decoupler":"2.2.0"}[x] if x in {"gseapy","decoupler"} else original(x))
    return calls


def test_signed_statistics_and_degenerate_cases():
    x,y=np.array([10,20,30]),np.array([2,4,8])
    for paired in [False,True]:
        s,p=exploratory_test(x,y,paired)
        expected=(stats.ttest_rel(np.log2(x+1),np.log2(y+1)) if paired else stats.ttest_ind(np.log2(x+1),np.log2(y+1),equal_var=False))
        assert s==pytest.approx(expected.statistic) and p==pytest.approx(expected.pvalue)
        assert exploratory_test(y,x,paired)[0]==pytest.approx(-s)
    s,p=exploratory_test([1,1,1],[2,2,2]); assert np.isnan(s) and p==1


def test_ora_contingency_and_bh():
    sets={"A":["a","b","c"],"B":["d","e","f"]}
    bg=set("abcdefghi"); queries={"up":set("ab"),"down":set("de")}
    table=_pathway_ora(sets,bg,queries,3,5)
    row=table[(table.pathway=="A")&(table.direction=="up")].iloc[0]
    assert len(table)==4 and row.overlap_count==2
    assert row.pval==pytest.approx(stats.fisher_exact([[2,1],[0,6]],alternative="greater").pvalue)
    assert (table.padj>=table.pval-1e-12).all()
    assert (table.padj<=1).all()


def test_integrated_boundaries_and_gateway(fixture,fake_engines):
    de,expr,meta,cfg,logs=fixture
    summary,ora,activity=run_module_f_pathway_analysis(*fixture)
    assert summary["status"]=="COMPLETED" and summary["gsea_status"]=="COMPLETED"
    assert summary["n_background_genes"]==100 and len(ora)==4
    assert activity.index.equals(expr.index) and activity.shape==(12,2)
    assert fake_engines[0][0]=="gsea" and len(fake_engines[0][1]["rnk"])==100
    assert fake_engines[1][0]=="activity"
    assert evaluate_gateway_5_pathway(ora,summary,{}).status in {"PASS","WARNING"}
    bad=ora.copy();bad.loc[0,"padj"]=1.5
    assert evaluate_gateway_5_pathway(bad,summary,{}).status=="FAIL"
    assert evaluate_gateway_5_pathway(ora,dict(summary,status="ERROR"),{}).status=="FAIL"


def test_no_significant_genes_is_not_failure(fixture,fake_engines):
    de,expr,meta,cfg,logs=fixture
    de["padj"]=1.
    summary,ora,activity=run_module_f_pathway_analysis(*fixture)
    assert ora.empty and summary["n_query_genes"]==0
    assert summary["n_ranked_genes"]==100 and summary["gsea_status"]=="COMPLETED"
    assert evaluate_gateway_5_pathway(ora,summary,{}).status=="WARNING"


def test_undefined_statistics_excluded(fixture,fake_engines):
    de,expr,meta,cfg,logs=fixture
    de.loc[0,"pseudobulk_t_statistic"]=np.nan
    de.loc[0,["pval","padj"]]=1.
    summary,ora,activity=run_module_f_pathway_analysis(*fixture)
    assert summary["n_background_genes"]==99 and summary["n_excluded_de_genes"]==1
    assert "GENE_000" not in fake_engines[0][1]["rnk"].gene.tolist()


def test_local_resource_validation(fixture):
    de,expr,meta,cfg,logs=fixture
    sets,info=_pathway_gene_sets(cfg)
    assert len(sets)==2 and len(info["sha256"])==64
    cfg["pathway_analysis"]["gene_set_species"]="Mus musculus"
    with pytest.raises(ValueError,match="species"):_pathway_gene_sets(cfg)


def test_error_manifest_no_old_success(fixture,fake_engines):
    de,expr,meta,cfg,logs=fixture
    run_module_f_pathway_analysis(*fixture)
    de.drop(columns="pseudobulk_t_statistic",inplace=True)
    with pytest.raises(ValueError,match="Rerun Module D"):
        run_module_f_pathway_analysis(*fixture)
    manifest=Path(cfg["paths"]["results_tables_dir"])/"pathway_run_summary.json"
    assert json.loads(manifest.read_text())["status"]=="ERROR"


def test_actual_gseapy_decoupler_integration(fixture):
    pytest.importorskip("gseapy");pytest.importorskip("decoupler")
    de,expr,meta,cfg,logs=fixture
    summary,ora,activity=run_module_f_pathway_analysis(*fixture)
    table=pd.read_csv(Path(cfg["paths"]["results_tables_dir"])/"pathway_enrichment_gsea.csv").set_index("pathway")
    assert table.loc["UP_PATHWAY","NES"]>0 and table.loc["DOWN_PATHWAY","NES"]<0
    assert activity.iloc[:6].UP_PATHWAY.mean()>activity.iloc[6:].UP_PATHWAY.mean()
    assert activity.iloc[6:].DOWN_PATHWAY.mean()>activity.iloc[:6].DOWN_PATHWAY.mean()
    assert evaluate_gateway_5_pathway(ora,summary,{}).status in {"PASS","WARNING"}


def test_backend_failure_is_not_demo_success(fixture,fake_engines,monkeypatch):
    def fail(**kwargs):
        raise RuntimeError("synthetic backend failure")
    monkeypatch.setattr(sys.modules["gseapy"],"prerank",fail)
    with pytest.raises(RuntimeError,match="backend failure"):
        run_module_f_pathway_analysis(*fixture)
    manifest=Path(fixture[3]["paths"]["results_tables_dir"])/"pathway_run_summary.json"
    assert json.loads(manifest.read_text())["status"]=="ERROR"
    assert not fake_engines


def test_dashboard_hides_failed_results(fixture,fake_engines,monkeypatch,tmp_path):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    import yaml
    de,expr,meta,cfg,logs=fixture
    page=Path(__file__).resolve().parents[1]/"app/pages/06_pathway_analysis.py"
    monkeypatch.chdir(tmp_path)
    proc=tmp_path/"processed"; proc.mkdir()
    tables=Path(cfg["paths"]["results_tables_dir"]);tables.mkdir()
    cfg["paths"].update(data_processed_dir=str(proc),logs_dir=logs)
    de.to_csv(tables/"differential_expression_results.csv",index=False)
    expr.to_csv(proc/"normalized_log1p_matrix.csv");meta.to_csv(proc/"processed_cell_metadata.csv")
    (tmp_path/"configs").mkdir()
    (tmp_path/"configs/default.yaml").write_text(yaml.safe_dump(cfg))
    (tmp_path/"configs/thresholds.yaml").write_text("gateway_5_pathway: {}\n")
    run_module_f_pathway_analysis(*fixture)
    app=AppTest.from_file(str(page),default_timeout=30).run()
    assert not app.exception and len(app.dataframe)==3
    (tables/"pathway_run_summary.json").write_text(json.dumps({"status":"ERROR","error":"test failed"}))
    app.run()
    assert not app.exception and len(app.dataframe)==0
    assert any("No current validated pathway results" in w.value for w in app.warning)
