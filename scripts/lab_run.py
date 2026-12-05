"""One isolated, explicit presentation analysis. Existing engines remain unchanged."""
import json, sys, traceback, shutil
from pathlib import Path
from datetime import datetime, timezone
import yaml
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from pipeline.lab_options import apply_options
from pipeline.lab_inputs import prepare_matrix, stage_fastqs, MAX_ENTRIES
from pipeline.execution import (run_module_b_upstream_qc,run_module_c_scanpy_analysis,run_module_d_differential_expression,run_module_e_grn_pyscenic,run_module_f_pathway_analysis,_pathway_gene_sets)
from pipeline.gateways import (evaluate_gateway_1_upstream,evaluate_gateway_2_scanpy_qc,evaluate_gateway_3_de,evaluate_gateway_4_pyscenic,evaluate_gateway_5_pathway)
from pipeline.validation import validate_expression_and_metadata
from pipeline.cellranger import validate_cellranger_inputs,read_cellranger_input
from scripts.generate_demo_dataset import build_demo_dataset

STAGES=['Input','Upstream','Scanpy','DE','GRN','Pathways']
def now(): return datetime.now(timezone.utc).isoformat()
def write_json(path,obj):
    tmp=path.with_suffix('.tmp'); tmp.write_text(json.dumps(obj,indent=2,default=str));tmp.replace(path)

def main(run):
    run=Path(run).resolve(); req=json.loads((run/'request.json').read_text()); cfg=yaml.safe_load((ROOT/'configs/default.yaml').read_text()); th=yaml.safe_load((ROOT/'configs/thresholds.yaml').read_text())
    status={'run_id':run.name,'mode':req['mode'],'name':req['name'],'started':now(),'state':'RUNNING','stages':{k:{'status':'PENDING'} for k in STAGES}}
    def save():write_json(run/'status.json',status)
    def mark(k,s,detail='',metrics=None):
        status['stages'][k]={'status':s,'detail':detail,'metrics':metrics or {},'updated':now()};save()
    def gate(k,g):
        mark(k,g.status,'; '.join(g.messages+g.warnings+g.errors),g.metrics);return g.status!='FAIL'
    def skip(k,msg):mark(k,'SKIPPED',msg)
    def failure(k,exc):mark(k,'FAIL',str(exc));traceback.print_exc()
    save(); active='Input'
    try:
        mode=req['mode']; demo=mode=='Demo'; raw=mode=='FASTQ'; contrast=bool(req.get('compare')) and not raw
        cfg['project'].update(name=req['name'],species='Homo sapiens',execution_backend='native_scanpy',input_mode=mode)
        paths=cfg['paths']; paths.update(data_processed_dir=str(run/'processed'),results_qc_dir=str(run/'qc'),results_plots_dir=str(run/'plots'),results_tables_dir=str(run/'tables'),results_reports_dir=str(run/'reports'),logs_dir=str(run/'logs'))
        for key in ('data_processed_dir','results_qc_dir','results_plots_dir','results_tables_dir','results_reports_dir','logs_dir'):Path(paths[key]).mkdir(exist_ok=True)
        for k in ('tf_list_path','feather_db_path','motif_annotations_path'):
            p=Path(cfg['grn_pyscenic'][k]);cfg['grn_pyscenic'][k]=str((ROOT/p).resolve())
        cfg['grn_pyscenic']['enable_external_pyscenic']=not demo
        cfg['grn_pyscenic']['num_workers']=2
        cfg['upstream'].update(enable_fastqc=raw,enable_multiqc=raw,enable_cellranger=raw)
        if not demo:
            th['gateway_2_scanpy_qc'].update(min_genes_per_cell=req['min_genes'],min_counts_per_cell=req['min_counts'],max_pct_counts_mt=req['mt'])
            cfg['scanpy_analysis'].update(n_top_genes=req['hvg'],n_pcs=30,n_neighbors=15)
        cfg['differential_expression'].update(reference_group=req.get('reference_group','Control'),treatment_group=req.get('treatment_group','Stimulated'),experimental_design=req.get('design','independent'))
        th['gateway_3_differential_expression']['warn_biological_replicates_per_condition']=3
        apply_options(cfg,th,req)
        mark(active,'RUNNING','Validating source and experiment design')
        if demo:
            counts=run/'processed'/'demo_counts.csv';meta=run/'processed'/'demo_metadata.csv';build_demo_dataset(str(counts),str(meta));contrast=True
        elif raw:
            for exe in ('cellranger','fastqc','multiqc'):
                if not shutil.which(exe):raise ValueError(exe+' is not available in PATH.')
            from pipeline.storage_policy import minimum_free_bytes
            min_disk = minimum_free_bytes(req['sample'], req['input'])
            if shutil.disk_usage(run).free < min_disk:raise ValueError(f'Required free storage: {min_disk / 1e9:.0f} GB.')
            if not Path(req['genome']).is_dir():raise ValueError('Select a valid extracted Cell Ranger reference directory.')
            staged=stage_fastqs(req['input'],req['sample'],run/'fastqs')
            cfg['upstream'].update(fastq_dir=str(staged),sample_id=req['sample'],transcriptome_ref=str(Path(req['genome']).resolve()),library_type=req['chemistry'],localcores=req['cores'],localmem_gb=req['mem'])
            counts=run/'processed'/'not_generated_yet.csv';meta=run/'processed'/'sample_metadata.csv'
            pd.DataFrame([{'sample_id':req['sample'],'condition':req['condition']}]).to_csv(meta,index=False)
        elif req.get('reused_cellranger_matrix'):
            from pipeline.studio_reuse import prepare_reused_cellranger
            counts,meta=prepare_reused_cellranger(req,run,ROOT/'runs')
        else:
            counts,meta=prepare_matrix(req['input'],req.get('metadata',''),req.get('layer','counts'),req['sample'],req['condition'],run/'processed')
        paths.update(counts_matrix_path=str(counts),metadata_path=str(meta));(run/'config.yaml').write_text(yaml.safe_dump(cfg));(run/'thresholds.yaml').write_text(yaml.safe_dump(th))
        if raw:
            _,_,files,warn=validate_cellranger_inputs(cfg,th['gateway_1_upstream']['min_fastq_file_size_bytes']);mark(active,'WARNING' if warn else 'PASS',warn or f'{len(files)} paired-read FASTQ files verified; full reads processed by Cell Ranger.')
        else:
            if not gate(active,validate_expression_and_metadata(str(counts),str(meta),expected_species='Homo sapiens')):raise ValueError('Input validation failed.')
        active='Upstream';mark(active,'RUNNING','FastQC / MultiQC / Cell Ranger' if raw else 'Checking input matrix')
        up=run_module_b_upstream_qc(cfg,logs_dir=paths['logs_dir'],thresholds=th);write_json(run/'upstream.json',up)
        if not gate(active,evaluate_gateway_1_upstream(cfg,th,up)):raise ValueError('Upstream validation failed. See upstream details.')
        if raw:
            x,_,_=read_cellranger_input(cfg,up)
            if x.shape[0]*x.shape[1]>MAX_ENTRIES:raise ValueError('Cell Ranger completed but matrix exceeds the presentation build dense-size limit. Outputs retained.')
        active='Scanpy';mark(active,'RUNNING','QC, normalization, PCA, UMAP, Leiden and markers')
        qc,expr,md,markers=run_module_c_scanpy_analysis(cfg,th,logs_dir=paths['logs_dir'],upstream_summary=up)
        if demo:qc['input_source']='synthetic_demo'
        if not gate(active,evaluate_gateway_2_scanpy_qc(qc,th)):raise ValueError('Scanpy quality gate failed.')
        de=None;active='DE'
        if contrast:
            mark(active,'RUNNING','Replicate-aware exploratory DE')
            try:
                if cfg['differential_expression']['experimental_design']=='independent' and 'donor_id' in md:
                    donors=md[['sample_id','donor_id']].drop_duplicates()
                    if donors.donor_id.isna().any() or donors.donor_id.astype(str).str.strip().eq('').any() or donors.donor_id.duplicated().any() or donors.sample_id.duplicated().any():raise ValueError('Independent design needs distinct donor IDs per sample; use paired design for repeated donors.')
                d=run_module_d_differential_expression(expr,md,cfg,logs_dir=paths['logs_dir'])
                if gate(active,evaluate_gateway_3_de(d,md,cfg,th)):de=d
            except Exception as exc:failure(active,exc)
        else:skip(active,'Condition DE not requested or single-sample FASTQ; no independent comparison.')
        active='GRN'
        if demo or req.get('grn'):
            mark(active,'RUNNING','Co-expression demo' if demo else 'GRNBoost2 → cisTarget → AUCell')
            try:
                g,_,_=run_module_e_grn_pyscenic(expr,md,cfg,logs_dir=paths['logs_dir']);gate(active,evaluate_gateway_4_pyscenic(g,th))
            except Exception as exc:failure(active,exc)
        else:skip(active,'External GRN not requested; optional for large real datasets.')
        active='Pathways';mark(active,'RUNNING','Gene-set enrichment and descriptive activity')
        try:
            if de is not None:
                f,ora,_=run_module_f_pathway_analysis(de,expr,md,cfg,logs_dir=paths['logs_dir']);gate(active,evaluate_gateway_5_pathway(ora,f,th))
            else:
                # Independent descriptive activity; no invented DE or ORA/GSEA.
                import decoupler as dc
                import matplotlib.pyplot as plt
                import seaborn as sns
                from importlib.metadata import version
                sets,resource=_pathway_gene_sets(cfg);expr=expr.loc[:,(expr!=0).any(axis=0)]
                sets={k:sorted(set(v)&set(expr.columns)) for k,v in sets.items()};pw=cfg['pathway_analysis']; low=int(pw['min_pathway_size']); high=int(pw['max_pathway_size']); method=pw['activity_method']
                sets={k:v for k,v in sets.items() if low<=len(v)<=high and len(v)<len(expr.columns)}
                if not sets:raise ValueError('No eligible pathway genes overlap input.')
                net=pd.DataFrame([(k,g,1.) for k,v in sets.items() for g in v],columns=['source','target','weight'])
                scores,p=getattr(dc.mt,method)(data=expr,net=net,tmin=low)
                if not scores.index.is_unique or not scores.columns.is_unique or set(scores.index)!=set(expr.index) or set(scores.columns)!=set(sets) or not np.isfinite(scores.to_numpy()).all():raise ValueError('Invalid descriptive activity result.')
                scores=scores.loc[expr.index];scores.to_csv(run/'tables'/'pathway_activity_scores.csv',index_label='cell_id');net.to_csv(run/'tables'/'pathway_activity_network.csv',index=False)
                fig,ax=plt.subplots(figsize=(10,5));sns.heatmap(scores.groupby(md['cluster'],observed=True).mean().iloc[:30,:30],cmap='vlag',center=0,ax=ax);ax.set_title('Descriptive gene-set activity by cluster');fig.tight_layout();fig.savefig(run/'plots'/'09_pathway_activity_heatmap.png',dpi=150);plt.close(fig)
                mark(active,'WARNING','Decoupler descriptive activity only; ORA/GSEA not applicable without valid DE. '+('Six demonstration gene sets; not comprehensive.' if resource['library']=='builtin_immune_hallmark' else 'Local GMT: '+resource['version']),{'activity_method':'decoupler_'+method,'decoupler_version':version('decoupler'),'activity_shape':list(scores.shape),'resource':resource})
        except Exception as exc:failure(active,exc)
    except Exception as exc:
        if status['stages'][active]['status']!='FAIL':failure(active,exc)
    finally:
        for k in STAGES:
            if status['stages'][k]['status']=='PENDING':skip(k,'Blocked by earlier failure')
        statuses=[v['status'] for v in status['stages'].values()]
        status['state']='PARTIAL / FAILED' if 'FAIL' in statuses else 'COMPLETED WITH NOTES' if any(s in statuses for s in ('WARNING','SKIPPED')) else 'COMPLETED';status['ended']=now();save()
        lines=['# Single-cell RNA-seq analysis report',f"Run: {run.name} | {req['name']} | Mode: {req['mode']}",f"Status: {status['state']}",f"Started: {status['started']} | Ended: {status['ended']}",'','Synthetic demo is not biological evidence. Real-data analyses require expert QC and design review.','']
        for k,v in status['stages'].items():lines.extend([f"## {k}: {v['status']}",v['detail'],''])
        (run/'reports').mkdir(exist_ok=True);(run/'reports'/'lab_summary.md').write_text('\n'.join(lines))
if __name__=='__main__':main(sys.argv[1])
