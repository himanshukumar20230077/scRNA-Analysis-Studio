"""Local guided lab presentation dashboard. Launch from project root."""
from pathlib import Path
import sys, json, os, subprocess, shutil, uuid
from html import escape
from datetime import datetime
import pandas as pd
import streamlit as st
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from pipeline.lab_inputs import discover_fastqs,fastq_pairs
from app.studio_presentation import lab_brand, credits, workflow_animation, purpose, theory, REPORT_CREDIT_HTML
RUNS=ROOT/'runs'; RUNS.mkdir(exist_ok=True)
st.set_page_config(page_title='Automated Single Cell Analysis Studio',page_icon='🧬',layout='wide')

PLOTS={
 'Scanpy': [('01_qc_metrics_violin.png','Cell quality distributions','Genes detected = number of expressed genes per cell. UMI counts approximate captured RNA molecules. Mitochondrial UMI percentage can flag stressed cells; the dashed lines are configured cutoffs, not universal biological rules.'),('02_qc_counts_vs_genes_scatter.png','Sequencing complexity','Each dot is a cell; position shows UMI depth and genes detected. Colour shows mitochondrial percentage. Outliers warrant review.'),('03_highly_variable_genes.png','Highly variable genes (HVGs)','Genes with unusually variable expression help distinguish cell states. They are used for dimensionality reduction; not all are differentially expressed.'),('04_umap_clusters_and_annotations.png','Cell landscape (UMAP)','Each dot represents a cell; nearby dots have similar expression patterns in the embedding. Leiden clusters are computational groups, not confirmed cell types; axes have no physical units.'),('05_cluster_markers_heatmap.png','Cluster marker genes','Rows are clusters, columns are genes. Colour shows mean normalized log expression. Markers suggest cell identity but need expert validation.')],
 'DE':[('06_differential_expression_volcano.png','Differential expression','Horizontal axis is log2 fold change (positive = higher in selected treatment); vertical axis is minus log10 FDR-adjusted p-value. The exploratory pseudobulk test compares independent samples or matched donors, not individual cells as replicates.')],
 'GRN':[('07_regulon_activity_heatmap.png','Regulatory network activity','A transcription factor can regulate genes; a regulon is a computationally inferred target set. AUCell measures enrichment of target genes in each cell. Demo co-expression scoring is NOT pySCENIC or actual AUCell. Inference does not establish causality.')],
 'Pathways':[('08_pathway_enrichment_barplot.png','Over-representation analysis (ORA)','ORA asks whether significant up/down genes are overrepresented in a gene set relative to the tested background. Longer bars mean smaller adjusted p-values; the dashed line is the configured FDR cutoff.'),('10_pathway_gsea_nes.png','Gene set enrichment analysis (GSEA)','NES is a normalized enrichment score: positive or negative indicates enrichment toward the top or bottom of the signed DE ranking. Check FDR in the table before interpreting significance. A zero permutation estimate is not an exact zero probability.'),('09_pathway_activity_heatmap.png','Decoupler pathway activity','Colour summarizes inferred gene-set enrichment per cluster. Positive scores indicate relative enrichment, not proof of pathway activation. Cell scores are descriptive, not independent donor-level significance.')]
}
TABLES={'Scanpy':['cluster_marker_genes.csv','highly_variable_genes.csv'],'DE':['differential_expression_results.csv','population_de_results.csv','population_de_status.csv'],'GRN':['grn_tf_target_adjacencies.csv','grn_regulon_membership.csv','regulon_auc_activity_matrix.csv'],'Pathways':['pathway_enrichment_ora.csv','pathway_enrichment_gsea.csv','pathway_activity_scores.csv','pathway_activity_network.csv','pathway_activity_pvalues.csv','pathway_gsea_ranking.csv']}


def read_json(p):
    try:return json.loads(p.read_text())
    except (OSError,ValueError):return {}

def download(p,label=None):
    if p.is_file():
        if p.stat().st_size<=50_000_000:st.download_button(label or f'Download {p.name}',p.read_bytes(),file_name=p.name,key=str(p)+":"+str(label or ""))
        else:st.caption(f'Large output saved on workstation: {p}')

def submit(req):
    with lock(RUNS):
        if any(state_alive(p) for p in managed_runs(RUNS)):
            st.error('Another analysis is active.'); return
        run=RUNS/(datetime.now().strftime('%Y%m%d-%H%M%S')+'-'+uuid.uuid4().hex[:8]);run.mkdir()
        (run/'request.json').write_text(json.dumps(req,indent=2));env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONPATH=str(ROOT))
        with (run/'worker.log').open('w') as log:
            proc=subprocess.Popen([sys.executable,str(ROOT/'scripts/lab_run.py'),str(run)],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,env=env,start_new_session=True)
        (run/'pid').write_text(str(proc.pid));st.session_state['run_selected']=run.name
    st.session_state['next_screen']='Dashboard';st.session_state['next_run']=run.name;st.rerun()

from app.run_management import runs as managed_runs, state_alive, reconcile, stop, delete, lock

# A local server-side browser: no GUI subprocess, no data copying or uploads.
MATRIX_TYPES={
    'CSV table':('.csv','.csv.gz'), 'TSV / TXT table':('.tsv','.tsv.gz','.txt','.txt.gz'),
    'AnnData (H5AD)':('.h5ad',), '10x HDF5 (H5)':('.h5',), '10x MEX folder':None,
}
FASTQ_TYPES={'All supported FASTQ formats':('.fastq.gz','.fq.gz','.fastq','.fq'),
             'Compressed FASTQ (.fastq.gz / .fq.gz)':('.fastq.gz','.fq.gz'),
             'Uncompressed FASTQ (.fastq / .fq)':('.fastq','.fq')}

def path_matches(path, suffixes):
    p=Path(path).expanduser()
    return p.is_dir() if suffixes is None else p.is_file() and p.name.lower().endswith(suffixes)

def browse_entries(directory, root, suffixes=None):
    root=Path(root).resolve(); directory=Path(directory).resolve()
    if not directory.is_relative_to(root):raise ValueError('Folder outside selected browsing root.')
    dirs=[]; files=[]
    for child in directory.iterdir():
        if child.name.startswith('.'):continue
        try:
            if not child.resolve().is_relative_to(root):continue
            if child.is_dir():dirs.append(child.name)
            elif suffixes and path_matches(child,suffixes):files.append(child.name)
        except OSError:continue
    return sorted(dirs,key=str.casefold),sorted(files,key=str.casefold)

def browse_path(label,key,*,suffixes=None,default='',helptext='',preview_suffixes=None):
    # Explicit root selection limits navigation; original manually entered paths remain supported.
    roots={n:str(p.resolve()) for n,p in [('Real datasets',Path.home()/'scrna_real_data'),('Project workspace',ROOT),('Genome references',Path.home()/'scrna_references'),('Home folder',Path.home()),('Workstation data',Path('/workstation_data'))] if p.is_dir()}
    with st.expander('Browse · '+label,expanded=key.startswith('input_')):
        rootname=st.selectbox('Browse location',list(roots),index=list(roots).index('Genome references') if key=='genome_path' and 'Genome references' in roots else 0,key=key+'_root',help='Files are on the Linux workstation. Choose a folder you are authorized to access.')
        root=Path(roots[rootname]); loc=key+'_directory'; prev=key+'_prevroot'
        if st.session_state.get(prev)!=rootname:
            st.session_state[loc]=str(root);st.session_state[prev]=rootname
        current=Path(st.session_state.get(loc,str(root)))
        st.caption('Current folder: '+str(current))
        try:dirs,files=browse_entries(current,root,suffixes or preview_suffixes)
        except (OSError,ValueError) as exc:st.warning(str(exc));dirs,files=[],[]
        if st.button('↑ Parent folder',key=key+'_up',disabled=current==root):
            st.session_state[loc]=str(current.parent);st.rerun()
        folder=st.selectbox('Open subfolder',['']+dirs,key=key+'_folder_'+str(current),format_func=lambda x:x or 'Choose folder')
        if st.button('Open folder',key=key+'_open',disabled=not folder):
            st.session_state[loc]=str((current/folder).resolve());st.rerun()
        if suffixes is None:
            if preview_suffixes:
                st.caption(f'{len(files)} matching files in this folder (subfolders are checked during FASTQ validation).')
                if files:
                    picked=st.selectbox('Or choose a FASTQ file to use its folder',['']+files,key=key+'_preview_'+str(current))
                    if picked: st.button('Use folder of selected FASTQ',key=key+'_use_preview',on_click=lambda:st.session_state.update({key:str(current)}))
            st.button('Use this folder',key=key+'_use_dir',on_click=lambda:st.session_state.update({key:str(current)}))
        else:
            selected=st.selectbox('Select file',['']+files,key=key+'_file_'+str(current),format_func=lambda x:x or 'Choose file')
            st.button('Use selected file',key=key+'_use_file',disabled=not selected,on_click=lambda:st.session_state.update({key:str(current/selected)}))
    if key not in st.session_state:st.session_state[key]=default
    return st.text_input(label,key=key,help=helptext).strip()

INPUT_GUIDE=[
 ('FASTQ','Select the folder containing paired 10x R1/R2 reads (.fastq, .fq, .fastq.gz, .fq.gz). Choose the actual sample prefix. Compatible naming example: PBMC_S1_L001_R1_001.fastq.gz and matching R2. One library per run; a human Cell Ranger transcriptome is required.'),
 ('CSV / TSV / TXT','Raw integer counts: rows are cells, columns are genes, first column is the unique cell ID. CSV uses commas; TSV/TXT uses tabs. Gzip versions are accepted. A transposed table can be recognized if matching metadata is supplied.'),
 ('H5AD','AnnData file containing raw counts in a named layer (usually counts), or X only when it holds raw integers. Embedded sample_id and condition may be used.'),
 ('10x H5','Cell Ranger filtered_feature_bc_matrix.h5 containing gene-expression counts, not an arbitrary HDF5 file.'),
 ('10x MEX','Select the extracted directory with matrix.mtx(.gz), features.tsv(.gz) or compatible genes.tsv, and barcodes.tsv(.gz). Do not select a single MTX file.'),
 ('Metadata','CSV/TSV/TXT table with cell_id, sample_id, condition; donor_id for paired designs. Cell IDs must match the matrix. Use real biological sample labels, not invented replicates.'),
 ('Genome reference','Select the extracted human Cell Ranger transcriptome folder containing reference.json and its required reference contents, not an archive or pySCENIC motif database.'),
 ('GMT pathway library','Human gene sets: tab-separated name, description, then gene symbols. Choose a documented release and record its version.'),
]

def format_instructions():
    with st.expander('ⓘ Input formats & selection instructions',expanded=False):
        topic=st.selectbox('Choose a file type to learn how to use it',[x[0] for x in INPUT_GUIDE],key='input_guide_topic')
        st.write(dict(INPUT_GUIDE)[topic])
        st.caption('Large data are selected from the server filesystem; this is not a browser upload. Use approved lab folders only.')

def new_analysis():
    st.header('Upload data & start analysis')
    purpose('Input')
    st.caption('Choose an input, check the settings, then start the analysis.')
    mode=st.radio('Input source',['FASTQ','Count matrix'],horizontal=True,help='FASTQ needs a compatible 10x library and reference. Count matrix starts after alignment.')
    format_instructions()
    if mode=='Demo':st.info('Practice with a synthetic PBMC dataset. The pipeline calculates real results from artificial counts; regulatory network scoring is a demonstration.')
    else:st.warning('Compatible human single-cell gene-expression libraries / raw UMI counts only. Research prototype; QC and design require expert review.')
    name=st.text_input('Experiment name',value='Synthetic PBMC demonstration' if mode=='Demo' else 'PBMC experiment',key='name_'+mode,help='A readable experiment label. Every analysis still receives a unique run ID.')
    req={'mode':mode,'name':name.strip()}
    if mode!='Demo':
        if mode=='FASTQ':
            dataset_root=Path('/workstation_data/Himanshu_btech_workspace/to analyse')
            st.caption('Dataset folder: '+str(dataset_root))
            st.button('Refresh datasets',key='refresh_fastq_datasets')
            try:
                folders=sorted(p.name for p in dataset_root.iterdir() if p.is_dir())
            except OSError as exc:
                st.error(str(exc));folders=[]
            dataset=st.selectbox('Select FASTQ dataset folder',[None,'.']+folders,key='fastq_dataset_v3',format_func=lambda x:'Choose dataset' if x is None else 'Files directly in to analyse' if x=='.' else x)
            req['input']=str((dataset_root/dataset).resolve()) if dataset is not None else ''
            if req['input']:st.caption('Selected directory: '+req['input'])
            input_ok=bool(req['input']) and path_matches(req['input'],None)
        else:
            fmt=st.selectbox('Count matrix file type',list(MATRIX_TYPES),help='Choose the actual file format. See input-format instructions above for required contents.')
            req['input']=browse_path('Count matrix location','input_matrix_'+fmt,suffixes=MATRIX_TYPES[fmt],helptext='Choose a file or an extracted 10x MEX directory, depending on the selected format.')
            input_ok=bool(req['input']) and path_matches(req['input'],MATRIX_TYPES[fmt])
        if req['input'] and not input_ok:st.warning('The selected path does not match the chosen input type or does not exist.')
        if mode=='FASTQ':
            st.caption('Supports .fastq.gz, .fq.gz, .fastq, .fq with 10x sample/lane naming. Uncompressed files are compressed into the run folder; originals are unchanged.')
            discovered={}
            if input_ok:
                try:discovered=discover_fastqs(req['input']);st.caption(f'{len(discovered)} compatible sample prefix(es) detected.')
                except Exception as exc:st.warning(str(exc))
            req['sample']=st.selectbox('Sample prefix (one library per run)',list(discovered) or [''],help='Choose one real 10x sample. Multiple libraries are not combined in this presentation build.')
            if req['sample']:
                try:st.success(f'{len(fastq_pairs(req["input"],req["sample"]))} compatible R1/R2 files found.')
                except Exception as exc:st.error(str(exc));req['sample']=''
            req['genome']=browse_path('Cell Ranger transcriptome reference directory','genome_path',default='/home/user/scrna_references/refdata-gex-GRCh38-2020-A',helptext='Select an extracted compatible human transcriptome folder containing reference.json; do not choose the archive or pySCENIC database.')
            req['chemistry']=st.selectbox('Library type (confirm actual assay)',['10x_3prime_v3','10x_3prime_v2','10x_3prime_v4','10x_5prime_v2','10x_5prime_v3'],help='Check the library preparation sheet; do not guess. Recorded for provenance; Cell Ranger auto-detects chemistry in this build.')
            st.caption('Library declaration is recorded; existing Cell Ranger wrapper uses automatic chemistry detection.')
            c1,c2=st.columns(2);req['cores']=c1.number_input('Cell Ranger CPU threads',min_value=8,max_value=32,value=8,help='Parallel CPU threads, allowed 8–32 here. Start at 8 if the shared server is busy. More cores can speed alignment.');req['mem']=c2.number_input('Cell Ranger RAM request (GB)',min_value=16,max_value=128,value=32,help='RAM requested from Cell Ranger, allowed 16–128 GB. 32 GB is the UI starting value, not a guarantee of sufficient memory; check the assay, dataset and available server RAM.')
            if not (Path(req['genome'])/'reference.json').is_file():st.warning('Genome reference not found. Real alignment cannot start until it is installed.')
            from pipeline.storage_policy import minimum_free_bytes
            min_disk = minimum_free_bytes(req.get('sample'), req.get('input'))
            if shutil.disk_usage(RUNS).free < min_disk:st.warning(f'Required free storage: {min_disk / 1e9:.0f} GB.')
            else:st.success(f'Storage check passed: {min_disk / 1e9:.0f} GB minimum.')
        else:
            req['sample']=st.text_input('Sample ID (if no metadata)','Sample_01',help='Use the real library identifier. If no metadata exists, all cells are assigned to this single sample.');req['metadata']=browse_path('Cell metadata table (optional for one sample)','metadata_path',suffixes=('.csv','.csv.gz','.tsv','.tsv.gz','.txt','.txt.gz'),helptext='Required columns: cell_id, sample_id, condition. Paired designs also require donor_id. Embedded H5AD metadata may be used.')
            req['layer']=st.text_input('H5AD raw counts layer',value='counts',help='Use X only if X contains raw integer counts, not normalized/log values.')
        req['condition']=st.text_input('Condition label (single-sample input)','Unspecified',help='Record the actual biological condition, e.g. Control. One sample cannot establish condition-level differential expression.')
        req['compare']=False if mode=='FASTQ' else st.checkbox('Compare conditions using biological replicates',value=False,help='Enable only when metadata contains genuine replicate samples in both conditions; not for single-sample FASTQ.')
        if req['compare']:
            req['reference_group']=st.text_input('Reference condition','Control',help='Baseline condition, exactly as written in metadata.');req['treatment_group']=st.text_input('Treatment condition','Stimulated',help='Comparison condition, exactly as written in metadata. Positive log2FC means higher in treatment.');req['design']=st.selectbox('Experimental design',['independent','paired'],help='Independent: different biological units. Paired: matched donors with both conditions and explicit donor_id.')
            st.warning('Use only genuine independent samples or explicitly matched donors. Exploratory tests are not batch-adjusted.')
            req['design_confirmed']=st.checkbox('I confirm that the metadata describes genuine biological samples and the selected design',value=False,help='Do not check if the donor/sample relationships are unknown or artificially generated. Review with the experiment owner.')
        req['grn']=st.checkbox('Run actual pySCENIC (optional, may take substantial time)',value=False,help='Infer human transcription factor networks using motif pruning and AUCell. Requires installed references and environment; may be slow.')
        with st.expander('Quality control settings · adjust for tissue and depth'):
            c1,c2=st.columns(2);req['min_genes']=c1.number_input('Min genes / cell',min_value=1,value=200,help=PARAM_GUIDE['min_genes_per_cell']);req['min_counts']=c2.number_input('Min UMIs / cell',min_value=1,value=500,help=PARAM_GUIDE['min_counts_per_cell'])
            c3,c4=st.columns(2);req['mt']=c3.number_input('Max mitochondrial %',min_value=0.,max_value=100.,value=20.,help=PARAM_GUIDE['max_pct_counts_mt']);req['hvg']=c4.number_input('HVG count',min_value=3,max_value=10000,value=2000,help=PARAM_GUIDE['n_top_genes'])
        st.caption('Current dense processing limit: 50 million matrix entries; suitable for small real datasets. Larger data needs memory optimization. No automatic cell-type annotation or doublet correction.')
    ready=bool(req['name']) and (mode=='Demo' or (input_ok and (not req.get('metadata') or path_matches(req['metadata'],('.csv','.csv.gz','.tsv','.tsv.gz','.txt','.txt.gz'))) and (mode!='FASTQ' or (bool(req.get('sample')) and (Path(req['genome'])/'reference.json').is_file() and shutil.disk_usage(RUNS).free>=min_disk and all(shutil.which(x) for x in ('cellranger','fastqc','multiqc'))))))
    if mode=='FASTQ' and not all(shutil.which(x) for x in ('cellranger','fastqc','multiqc')):st.error('Required sequencing analysis software is missing. Contact the lab administrator.')
    if req.get('compare') and not req.get('design_confirmed'):ready=False
    if any(state_alive(p) for p in RUNS.iterdir() if p.is_dir()):ready=False;st.warning('Another local run is still active. Wait for it to finish before starting another.')
    pending=st.session_state.get('pending_module_options',{})
    if pending:
        st.info('Saved module settings override overlapping fields above for this new run. Review before starting.')
        with st.expander('Review saved module settings'):
            for stage,settings in pending.items():
                st.markdown('**'+stage+'**')
                st.dataframe(pd.DataFrame(param_rows(settings)),hide_index=True,use_container_width=True)
        if st.button('Clear saved module settings'):
            st.session_state.pop('pending_module_options',None);st.rerun()
        req['module_options']=pending
        if mode=='Demo' and pending.get('GRN',{}).get('external_requested'):ready=False;st.warning('Clear the real GRN setting or select real input.')
    if st.button('Start analysis',type='primary',disabled=not ready):submit(req)

STAGE_LABELS = {'Input':'Input validation','Upstream':'FASTQ & alignment','Scanpy':'Downstream Analysis','DE':'Differential expression','GRN':'Regulatory networks','Pathways':'Pathway analysis'}
VALID = {'PASS','WARNING'}

def plot_card(run, item):
    filename,title,meaning=item
    p=run/'plots'/filename
    if not p.is_file():return False
    st.subheader(title)
    st.image(str(p),use_container_width=True)
    st.markdown('**How to read this graph**')
    st.caption(meaning)
    download(p)
    return True

def stage_results(run, stages, k):
    v=stages.get(k,{})
    st.header(STAGE_LABELS[k])
    purpose(k)
    module_settings(run,k)
    stage_status(stages,k)
    report_button(run,stages,[k],'Download module report (HTML)')
    if v.get('status') not in VALID:
        st.info(f"{v.get('status','PENDING')}: {v.get('detail') or 'No validated results available for this stage.'}")
        return
    if k=='GRN':
        manifest=read_json(run/'tables'/'grn_run_summary.json')
        mode=manifest.get('execution_mode') or v.get('metrics',{}).get('execution_mode')
        if mode=='coexpression_aucell_demo' or read_json(run/'request.json').get('mode')=='Demo':
            st.warning('Demonstration GRN: co-expression and rank scores, not actual motif-pruned pySCENIC or AUCell.')
    items=PLOTS[k]
    count=sum(plot_card(run,item) for item in items)
    if not count:st.warning('This stage has no saved plot files. Check its logs and available result tables.')
    elif k=='Pathways' and not (run/'plots'/'10_pathway_gsea_nes.png').is_file():
        st.caption('ORA/GSEA may be inapplicable without a valid condition comparison. See stage details.')
    for filename in TABLES[k]:
        p=run/'tables'/filename
        if p.is_file():
            with st.expander(filename.replace('_',' ').removesuffix('.csv').capitalize()+' · table and download'):
                try:
                    st.dataframe(pd.read_csv(p,nrows=500),use_container_width=True)
                    st.caption('Preview up to 500 rows; download the complete table below.')
                except Exception as exc:st.warning('Table preview unavailable: '+str(exc))
                download(p)
    if k=='Scanpy':download(run/'processed'/'scanpy_processed.h5ad','Download processed AnnData (H5AD)')

def upstream_results(run,stages):
    st.header('Preprocessing · sequencing quality & alignment')
    purpose('Upstream')
    module_settings(run,'Upstream')
    report_button(run,stages,['Upstream'],'Download preprocessing report (HTML)')
    st.caption('FastQC checks raw reads. MultiQC combines QC summaries. Cell Ranger aligns compatible 10x reads and counts captured molecules.')
    stage_status(stages,'Upstream')
    up=read_json(run/'upstream.json')
    for key,title in [('fastqc_status','FastQC'),('multiqc_status','MultiQC'),('cellranger_status','Cell Ranger')]:
        st.write(f"**{title}:** {up.get(key,'NOT AVAILABLE')}")
    if read_json(run/'request.json').get('mode')!='FASTQ':st.info('This run started from counts, not raw reads. Raw sequencing QC and alignment were not performed.')
    if stages.get('Upstream',{}).get('status') in VALID:
        for p in sorted((run/'qc').rglob('*.html')):download(p)
        m=up.get('cellranger_matrix_dir')
        if m:
            for name in ('metrics_summary.csv','web_summary.html'):
                p=Path(m).parent/name
                if p.is_file() and name.endswith('.csv'):st.dataframe(pd.read_csv(p).T,use_container_width=True)
                download(p)

def report_results(run,alive):
    st.header('Analysis report & files')
    purpose('Reports')
    if not alive:report_button(run,read_json(run/'status.json').get('stages',{}),list(STAGE_LABELS),'Download report (HTML)')
    else:st.info('Complete report is available after this run ends.')
    p=run/'reports'/'lab_summary.md'
    if p.is_file() and not alive:
        st.markdown(p.read_text());download(p,'Download run-specific report (Markdown)')
    else:st.info('Report will appear after the worker finishes.')
    for f in ('status.json','request.json','config.yaml','thresholds.yaml'):download(run/f)
    log=run/'worker.log'
    if log.is_file():
        with st.expander('Technical execution log'):
            with log.open('rb') as f:f.seek(max(0,log.stat().st_size-12000));st.code(f.read().decode(errors='replace'))
        download(log)

NAV = ['Dashboard','01 · Upload data','02 · Preprocessing','03 · Downstream Analysis','04 · Differential Expression','05 · Gene Regulatory Networks','06 · Pathway Analysis','07 · Reports','08 · Experiment Management']
MODULE_PAGES = {NAV[2]:'Upstream',NAV[3]:'Scanpy',NAV[4]:'DE',NAV[5]:'GRN',NAV[6]:'Pathways'}

def stage_status(stages,k):
    v=stages.get(k,{})
    status=v.get('status','PENDING')
    detail=v.get('detail','') or 'No result for this stage yet.'
    msg=f'{status} — {detail}'
    if status=='PASS':st.success(msg)
    elif status=='WARNING':st.warning(msg)
    elif status=='FAIL':st.error(msg)
    else:st.info(msg)
    if v.get('metrics'):
        with st.expander('Advanced diagnostics',expanded=False):st.json(v['metrics'],expanded=False)

def run_context(run):
    req=read_json(run/'request.json');s=read_json(run/'status.json');alive=state_alive(run)
    state=s.get('state','STARTING')
    if state in ('RUNNING','STARTING') and not alive:state='INTERRUPTED / CHECK LOG'
    st.caption(f"Experiment: {req.get('name','Analysis')}  |  Run: {run.name}")
    if req.get('parent_run_id'):st.caption('Reanalysis of: '+str(req['parent_run_id']))
    if req.get('alignment_source_run_id'):st.caption('Reused alignment from: '+str(req['alignment_source_run_id'])+' · Original upstream reports remain in that experiment.')
    if req.get('mode')=='Demo':st.warning('Synthetic demonstration — artificial counts, not real sequencing. GRN is a labelled approximation.')
    else:st.caption('Research analysis · '+str(req.get('mode','Unknown input')))
    if state=='COMPLETED':st.success('Analysis completed')
    elif state=='COMPLETED WITH NOTES':st.info('Analysis completed with notes. See individual modules for details.')
    elif 'FAIL' in state or 'INTERRUPTED' in state:st.error('Run status: '+state)
    else:st.info('Run status: '+state)
    if alive:
        st.button('Refresh progress',key='refresh_progress')
        st.caption('Analysis continues independently of the browser. Keep the workstation running.')
    return s.get('stages',{}),alive

def overview(stages):
    done=sum(stages.get(k,{}).get('status','PENDING') not in ('RUNNING','PENDING') for k in STAGE_LABELS)
    st.progress(done/len(STAGE_LABELS),text=f'{done} of {len(STAGE_LABELS)} stages resolved (including skipped/failed)')
    completed=sum(stages.get(k,{}).get('status') in VALID for k in STAGE_LABELS)
    skipped=sum(stages.get(k,{}).get('status')=='SKIPPED' for k in STAGE_LABELS)
    failed=sum(stages.get(k,{}).get('status')=='FAIL' for k in STAGE_LABELS)
    st.caption(f'{completed} completed with results · {skipped} skipped · {failed} failed')
    qc=stages.get('Scanpy',{}).get('metrics',{})
    if stages.get('Scanpy',{}).get('status') in VALID:
        for vals in [[('Input cells','initial_cells'),('Retained cells','retained_cells')],[('Retained genes','retained_genes'),('Clusters','n_clusters_found')]]:
            for col,(label,k) in zip(st.columns(2),vals):col.metric(label,qc.get(k,'—'))
    st.subheader('Analysis workflow')
    for k,label in STAGE_LABELS.items():
        status=str(stages.get(k,{}).get('status','PENDING'))
        cls='ok' if status=='PASS' else 'warn' if status=='WARNING' else 'bad' if status=='FAIL' else 'neutral'
        st.markdown(f'<div class="workflow-row"><span>{escape(label)}</span><span class="stage-chip {cls}">{escape(status)}</span></div>',unsafe_allow_html=True)
    st.info('Use the sidebar to open each module and its graphs. Create a new experiment in Upload data. Reports and downloads have their own page.')

def user_guide():
    st.subheader('How to use the studio')
    steps=[('1 · Upload data','Choose FASTQ for compatible human 10x reads, or Count matrix for already quantified raw counts. Browse the workstation folder/file, choose format and complete metadata.'),('2 · Preprocessing','Review sequencing QC and reference readiness. Set cell filters for the next run. FASTQ mode runs FastQC, MultiQC and Cell Ranger; matrix mode skips these upstream tools.'),('3 · Downstream Analysis','Choose HVGs, PCA, neighbour count and clustering resolution. Inspect QC plots, UMAP and markers; clusters are not automatically confirmed cell types.'),('4 · Differential expression','Use two conditions with genuine biological replicates or matched donors. Review FDR, effect sizes and the selected contrast; a single sample does not support condition-level DE.'),('5 · Regulatory networks','Select actual pySCENIC for suitable real human data if references are installed. Demo network results are explicitly approximate.'),('6 · Pathway analysis','Choose gene sets, enrichment cutoffs and activity method. ORA/GSEA require valid DE; single-sample runs can show descriptive pathway activity.'),('7 · Reports','Select the correct experiment in the sidebar and download module HTML reports, graphs and CSVs. The Reports page includes the combined report and configuration. Browser Print → Save as PDF converts HTML.'),('8 · Change settings / rerun','Use Change analysis settings, save settings for the next analysis, then go to Upload data and start a fresh run. Saved results remain unchanged. Use Clear saved module settings to remove overrides; the new run has its own ID.')]
    with st.expander('Step-by-step operating instructions',expanded=True):
        for title,desc in steps:st.markdown('**'+title+'**');st.write(desc)
    with st.expander('Supported input formats and metadata'):
        for title,desc in INPUT_GUIDE:st.markdown('**'+title+'**');st.write(desc)
    theory={
     'Sequencing & input':[('scRNA-seq','Measures RNA expression in individual captured cells, allowing cellular heterogeneity to be studied.'),('Read / FASTQ','Sequenced bases plus quality scores; paired reads have distinct roles in a 10x assay.'),('Cell barcode','Sequence used to associate reads with a captured cell.'),('UMI','Molecular tag used to estimate distinct captured RNA molecules after deduplication.'),('Reference transcriptome','Genome sequence and gene annotations used to assign reads to genes.'),('Cell Ranger','Processes compatible 10x libraries to obtain cell-by-gene UMI counts and alignment metrics.'),('FastQC / MultiQC','FastQC summarizes sequencing-read quality; MultiQC aggregates reports. Warnings need assay-aware interpretation.'),('Count matrix','Rows are cells and columns are genes in the studio CSV format; entries are raw integer UMI counts.'),('H5AD / AnnData','Structured expression file with cell annotations, gene annotations and matrices/layers.')],
     'Cell quality & clustering':[('Detected genes','Number of genes with nonzero counts per cell.'),('Mitochondrial fraction','Percent of cellular UMI counts assigned to mitochondrial genes; high values may indicate stress or genuine tissue characteristics.'),('Doublet / ambient RNA','Two captured cells in one partition, or background RNA contamination; this build does not automatically correct either.'),('Normalization / log1p','Adjusts for library depth and compresses large values; raw counts are preserved separately.'),('HVG','Highly variable gene; used to capture major differences among cells.'),('PCA','Linear compression of gene expression into principal components.'),('Neighbours','Graph of nearby cells in reduced expression space.'),('UMAP','Two-dimensional embedding of local expression similarities; axes have no physical unit.'),('Leiden cluster','A computational community of similar cells, not definitive cell-type identity.'),('Marker gene','Gene enriched in a group; useful for annotation with expert review.')],
     'Statistics & regulation':[('Biological replicate','Independent biological sample, not another cell from the same donor.'),('Paired design','Matched measurements from the same biological unit under both conditions.'),('Pseudobulk / CPM','Aggregate raw counts per sample, then normalize per million counts; this build uses exploratory log2-CPM tests.'),('Log2 fold change','Logarithm of the expression ratio; +1 roughly twofold higher and −1 roughly half, subject to the method pseudocount.'),('p-value / FDR','p-value measures evidence against a null model; adjusted values account for multiple testing. Neither is the probability that a specific biological claim is true.'),('Volcano plot','Effect size on x-axis and adjusted statistical evidence on y-axis.'),('Transcription factor / regulon','A regulatory protein and its inferred target gene set; prediction does not prove direct causation.'),('GRNBoost2 / cisTarget / AUCell','Infers expression associations, prunes using motif evidence, then scores target-gene enrichment per cell.')],
     'Pathway interpretation':[('Gene set / GMT','A curated group of related genes, stored in a tab-separated gene-set file.'),('ORA','Tests whether selected significant genes are overrepresented relative to the eligible tested background.'),('GSEA / ES / NES','Tests whether a gene set is concentrated at the top or bottom of a full signed ranking; NES normalizes enrichment relative to a null distribution.'),('Leading edge','Subset of ranked genes driving an enrichment result.'),('Decoupler','Infers descriptive gene-set activity from expression. Z-score and ULM scores are not interchangeable.'),('Heatmap','Color-coded matrix; read the color legend and row/column labels before interpreting scores.'),('Quality gate','PASS: checks met; WARNING: limitations; FAIL: invalid/incomplete; SKIPPED: not executed. A pass is not proof of biological truth.')]
    }
    st.subheader('Theory & scientific glossary')
    for title,entries in theory.items():
        with st.expander(title):
            for term,definition in entries:st.markdown('**'+term+'**');st.write(definition)
    with st.expander('Parameter reference · recommended starting points'):
        st.caption('Examples are not universal biological thresholds. Adjust to the tissue, sequencing depth, experiment design and QC distributions.')
        for key,description in PARAM_GUIDE.items():st.markdown('**'+OPTION_LABELS[key][0]+'**');st.write(description)
    with st.expander('Troubleshooting and safety'):
        st.write('Start disabled: check input format, sample pairing, genome reference, disk space, software availability and whether another run is active. No graphs: check the selected experiment and stage status. Failed or skipped stages may not have plots. For missing references, contact the administrator rather than bypassing checks. Never fabricate replicates or interpret demonstration data as biological evidence.')
        st.caption('Local research prototype, not a clinical diagnostic system or a secure multi-user service. Use authorized workstation paths only.')
    st.markdown('Further reading: [Scanpy preprocessing](https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering.html) · [Single-cell QC best practices](https://www.sc-best-practices.org/preprocessing-visualization/quality-control/) · [GSEApy methods](https://gseapy.readthedocs.io/en/latest/run.html)')


# Editable settings are applied only to a fresh isolated run, never to saved output.
import base64
import copy
import yaml
from pipeline.lab_options import LIMITS, SECTIONS, apply_options

PARAM_GUIDE={
 'min_genes_per_cell':'Meaning: minimum detected genes in a cell. Significance: filters sparse/low-quality cells. Start around 200 for typical PBMC counts; inspect QC first. Demo uses 5. Do not use one cutoff for every tissue.',
 'max_genes_per_cell':'Meaning: upper detected-gene cutoff. Significance: extreme values may indicate multiplets or genuine high-RNA cells. Start from the upper tail of your QC distribution (demo 8000); expert review is needed. Must be at least the minimum. Not a doublet detector.',
 'min_counts_per_cell':'Meaning: minimum total UMI counts. Significance: removes very shallow cells. 500 is a starting example for PBMC; demo 20. Review sequencing depth and tissue.',
 'min_cells_per_gene':'Meaning: number of cells in which a gene must be detected. Significance: removes very rare features. Start at 3, increasing only with adequate cell numbers; rare populations may be affected.',
 'max_pct_counts_mt':'Meaning: maximum mitochondrial UMI fraction in percent. Significance: high values can indicate stress or tissue biology. 20% is a starting example, not a universal threshold. Review sample-specific distributions.',
 'n_top_genes':'Meaning: highly variable genes selected for dimensionality reduction. Significance: emphasizes informative features. Start with 2000 for real PBMC; demo 50. Cannot use more genes than are retained.',
 'n_pcs':'Meaning: requested principal components. Significance: compresses expression while retaining structure. Try 30 for real PBMC or 10 for demo; inspect variance and available cells/features.',
 'n_neighbors':'Meaning: number of nearby cells in the expression graph. Significance: small values emphasize local detail; larger values smooth structure. Try 15 for real data or 10 for demo; must be appropriate for cell count.',
 'clustering_resolution':'Meaning: Leiden granularity. Significance: higher values tend to split clusters. Start around 0.5–1.0, then check marker coherence and sample representation; not a cell-type count.',
 'top_n_markers_per_cluster':'Meaning: leading marker genes exported per cluster. Significance: controls how many candidates are reviewed, not the number of cell types. Start at 10; validate marker identity independently.',
 'fdr_threshold':'Meaning: adjusted significance cutoff. Significance: controls the expected false-discovery proportion under the method assumptions. 0.05 is a common starting choice; 0.10 may be exploratory. Report the selected cutoff.',
 'log2fc_threshold':'Meaning: minimum absolute log2 expression change. Significance: filters small effects. Start at 0.5 (~1.41-fold) or 1 (2-fold), depending on the biological question; positive sign refers to treatment vs reference.',
 'num_workers':'Meaning: parallel pySCENIC workers. Significance: more workers may accelerate computation but consume RAM/CPU. Start with 2–4 on a shared workstation and check available resources.',
 'auc_threshold':'Meaning: fraction of ranked genes included in AUC enrichment. Significance: smaller fractions focus on top ranks. Start at 0.05 (verified setting); cisTarget threshold must not exceed rank threshold divided by database gene count.',
 'nes_threshold':'Meaning: minimum motif normalized enrichment score in cisTarget. Significance: higher cutoffs retain stronger motif evidence but can remove valid candidates. Start at 3.0, the verified setting.',
 'permutation_num':'Meaning: random gene-set permutations for GSEA. Significance: larger values improve numerical resolution but cost time. Start at 1000; increase for sensitivity checks. Reported zero p/q is not exact zero.',
 'min_pathway_size':'Meaning: minimum matched genes per gene set. Significance: tiny sets can be unstable. Start at 15 for a full human library; demo uses 3 because it has few genes.',
 'max_pathway_size':'Meaning: maximum matched genes per set. Significance: excludes overly broad pathways. Start at 500; must be at least the minimum.',
}

OPTION_LABELS={
 'min_genes_per_cell':('Minimum genes per cell','Remove cells with too few detected genes.'),
 'max_genes_per_cell':('Maximum genes per cell','Flag extreme complexity; not a complete doublet detector.'),
 'min_counts_per_cell':('Minimum UMI counts per cell','Remove very low-depth cells.'),
 'min_cells_per_gene':('Minimum cells expressing a gene','Exclude genes observed in too few cells.'),
 'max_pct_counts_mt':('Maximum mitochondrial UMI %','High fractions may indicate stressed cells; tissue-dependent.'),
 'n_top_genes':('Highly variable genes','Genes used to capture major differences between cells.'),
 'n_pcs':('Principal components','Number of dimensions requested for PCA; effective count is data-dependent.'),
 'n_neighbors':('Nearest neighbours','Local neighbourhood size used for graph construction.'),
 'clustering_resolution':('Leiden resolution','Higher values tend to produce more clusters.'),
 'top_n_markers_per_cluster':('Marker genes per cluster','Number of leading markers displayed/exported per cluster.'),
 'fdr_threshold':('FDR cutoff','Maximum adjusted significance threshold; smaller is stricter.'),
 'log2fc_threshold':('Absolute log2 fold change','Minimum magnitude of expression difference.'),
 'num_workers':('Worker processes','External pySCENIC parallelism; limited for shared workstation.'),
 'auc_threshold':('AUC threshold','Fraction of the gene ranking considered in enrichment.'),
 'nes_threshold':('Minimum motif NES','Minimum normalized enrichment score for cisTarget.'),
 'permutation_num':('GSEA permutations','More permutations increase numerical resolution and runtime.'),
 'min_pathway_size':('Minimum matched genes','Smallest eligible gene set after overlap with input.'),
 'max_pathway_size':('Maximum matched genes','Largest eligible gene set after overlap with input.'),
}
CONSTRAINTS={
 'Preprocessing':'Select the FASTQ directory, reference, CPU and RAM in Upload data. FASTQ requires a compatible human 10x library, paired R1/R2, an extracted transcriptome, installed tools and estimated working storage based on FASTQ input size. Raw sequencing QC cannot be disabled for FASTQ. Cell filters below are applied by Scanpy, not Cell Ranger. Thresholds are dataset-dependent.',
 'Scanpy':'Raw nonnegative integer counts; at least 30 retained cells and 15 genes under current gateway defaults. Dense limit: 50 million entries. Clusters are not validated cell types; no automatic doublet correction.',
 'DE':'Condition comparison requires genuine independent samples or matched donors; single-sample FASTQ is skipped. Welch/paired pseudobulk tests are exploratory, not batch-adjusted. Choose comparison groups and design in Upload data.',
 'GRN':'Demo uses a clearly labelled approximation. Real mode requires human TF, ranking and motif references and the separate pySCENIC environment. No fallback on external failure. Inferred networks do not prove causality.',
 'Pathways':'Human gene symbols and valid gene-set overlap required. ORA/GSEA require valid condition DE; otherwise only descriptive Decoupler activity runs. Built-in six sets are demonstration resources, not comprehensive. Per-cell activity is not donor-level evidence.'}

def yaml_read(path):
    try:return yaml.safe_load(path.read_text()) or {}
    except (OSError,ValueError,yaml.YAMLError):return {}

# Dashboard V7 parameter management. Existing runner/engines are unchanged.

EXTRA_LABELS = {
    'enable_population_de': ('Within-cluster condition comparison', 'Requires adequate independent samples within each population.'),
    'external_requested': ('Actual pySCENIC requested', 'Whether motif-pruned regulatory inference was requested; not proof of execution.'),
    'activity_method': ('Activity scoring method', 'Descriptive z-score or linear-model activity estimate.'),
    'gene_set_library': ('Gene-set library', 'Defines the biological sets used for enrichment and scoring.'),
    'gene_set_path': ('Local GMT resource', 'Path to the selected human gene-set file.'),
    'gene_set_version': ('Gene-set release', 'Documents the exact library release.'),
    'reference_group': ('Reference condition', 'Baseline group for the comparison.'),
    'treatment_group': ('Treatment condition', 'Positive log2 fold change denotes higher expression here.'),
    'experimental_design': ('Experimental design', 'Independent biological samples or matched donors.'),
    'sample_id': ('Sample identifier', 'Identifies the biological library.'),
    'localcores': ('Cell Ranger CPU threads', 'Requested parallel CPU allocation.'),
    'localmem_gb': ('Cell Ranger RAM (GB)', 'Requested memory allocation.'),
    'transcriptome_ref': ('Genome reference', 'Reference assembly and gene annotation used for quantification.'),
    'library_type': ('Declared library chemistry', 'Recorded assay; the backend detects chemistry automatically.'),
}
EFFECTS = {
    'min_genes_per_cell': ('Retains more low-complexity cells.', 'Removes more low-complexity cells.'),
    'max_genes_per_cell': ('Excludes more high-complexity cells.', 'Retains more high-complexity cells, including possible multiplets.'),
    'min_counts_per_cell': ('Retains shallower cells.', 'Removes more shallow cells.'),
    'min_cells_per_gene': ('Retains rarer genes.', 'Removes more rarely detected genes.'),
    'max_pct_counts_mt': ('Stricter mitochondrial filtering.', 'Retains more high-mitochondrial cells.'),
    'n_top_genes': ('Fewer variable features.', 'More features; may include noise.'),
    'n_pcs': ('More compression; may omit structure.', 'More dimensions; may retain noise.'),
    'n_neighbors': ('Emphasizes local neighborhoods.', 'Smooths broader structure.'),
    'clustering_resolution': ('Usually fewer, broader clusters.', 'Usually more, finer clusters.'),
    'top_n_markers_per_cluster': ('Shorter marker list.', 'More marker candidates to review.'),
    'fdr_threshold': ('Stricter evidence threshold.', 'More discoveries, higher allowed FDR.'),
    'log2fc_threshold': ('Includes smaller effects.', 'Requires larger effects.'),
    'num_workers': ('Lower concurrency and resource use.', 'Higher concurrency and resource use.'),
    'auc_threshold': ('Focuses on fewer top-ranked genes.', 'Includes a larger fraction of ranks.'),
    'nes_threshold': ('Allows weaker motif evidence.', 'Requires stronger motif evidence.'),
    'permutation_num': ('Faster, coarser numerical resolution.', 'More computation, finer numerical resolution.'),
    'min_pathway_size': ('Includes smaller gene sets.', 'Excludes more small gene sets.'),
    'max_pathway_size': ('Excludes more broad sets.', 'Allows broader sets.'),
}
EDIT_EXTRAS = {'DE':('enable_population_de',), 'GRN':('external_requested',),
               'Pathways':('activity_method','gene_set_library','gene_set_path','gene_set_version')}


def param_label(field):
    return (OPTION_LABELS.get(field) or EXTRA_LABELS.get(field) or (field.replace('_',' ').capitalize(), 'Recorded configuration value.'))


def param_value(v):
    if v is None: return 'Not recorded'
    if isinstance(v,bool): return 'Yes' if v else 'No'
    if isinstance(v,(dict,list)): return json.dumps(v,ensure_ascii=False,default=str)
    return str(v)


def param_rows(values):
    return [{'Parameter':param_label(k)[0], 'Value used':param_value(v), 'Purpose':param_label(k)[1]} for k,v in values.items()]


def editable_options(cfg, th, req, stage):
    section=(th if stage=='Preprocessing' else cfg).get(SECTIONS[stage],{})
    out={k:section[k] for k in (*LIMITS[stage], *EDIT_EXTRAS.get(stage,())) if k in section}
    if stage=='GRN': out['external_requested']=bool(req.get('grn',False))
    if stage=='DE': out.setdefault('enable_population_de',False)
    if stage=='Pathways':
        out.setdefault('activity_method','zscore');out.setdefault('gene_set_library','builtin_immune_hallmark')
        out.setdefault('gene_set_path','');out.setdefault('gene_set_version','')
    return out


def default_options(cfg,th,stage,mode):
    out=editable_options(cfg,th,{},stage)
    # Match actual runner's non-demo starting values, not the small demo profile.
    if stage=='Preprocessing' and mode!='Demo': out.update(min_genes_per_cell=200,min_counts_per_cell=500,max_pct_counts_mt=20.)
    if stage=='Scanpy' and mode!='Demo': out.update(n_top_genes=2000,n_pcs=30,n_neighbors=15)
    if stage=='GRN': out.update(num_workers=2,external_requested=False)
    return out


def reanalysis_request(run, saved, cfg, th, pending):
    """Create a new count-matrix run using successful alignment; never mutate parent."""
    if not run or not saved or not cfg or not th: raise ValueError('A recorded experiment with saved configuration is required.')
    status=read_json(run/'status.json')
    if state_alive(run) or status.get('state') not in ('COMPLETED','COMPLETED WITH NOTES','PARTIAL / FAILED'):
        raise ValueError('Select a finished experiment.')
    req=copy.deepcopy(saved)
    mode=saved.get('mode')
    if mode=='FASTQ':
        if status.get('stages',{}).get('Upstream',{}).get('status') not in VALID:
            raise ValueError('No successful alignment is recorded for this experiment.')
        up=read_json(run/'upstream.json')
        if up.get('cellranger_status')!='COMPLETED': raise ValueError('Cell Ranger completion was not recorded.')
        raw=up.get('cellranger_matrix_dir')
        if not raw: raise ValueError('Cell Ranger matrix path was not recorded. Use Upload data to select the count matrix.')
        matrix=Path(raw).resolve()
        if not matrix.is_relative_to((run/'processed').resolve()) or not matrix.is_dir():
            raise ValueError('The saved Cell Ranger matrix is missing or outside this experiment.')
        if not any((matrix/x).is_file() for x in ('matrix.mtx.gz','matrix.mtx')) or not any((matrix/x).is_file() for x in ('features.tsv.gz','features.tsv','genes.tsv.gz','genes.tsv')) or not any((matrix/x).is_file() for x in ('barcodes.tsv.gz','barcodes.tsv')):
            raise ValueError('The saved Cell Ranger matrix directory is incomplete.')
        # Reuse raw UMI counts, not the filtered/log-transformed Scanpy H5AD.
        req.update(mode='Count matrix',input=str(matrix),metadata='',layer='counts',compare=False,design_confirmed=False)
        for field in ('genome','chemistry','cores','mem'): req.pop(field,None)
        req['reused_cellranger_matrix']=str(matrix)
        req['alignment_source_run_id']=run.name
    elif mode=='Count matrix':
        if not Path(saved.get('input') or '/nonexistent').exists(): raise ValueError('The original count matrix is missing.')
        if saved.get('metadata') and not Path(saved['metadata']).is_file(): raise ValueError('The original metadata is missing.')
        if saved.get('compare') and not saved.get('design_confirmed'): raise ValueError('The biological design was not confirmed.')
    elif mode!='Demo': raise ValueError('Unsupported saved input mode.')
    allopts={stage:editable_options(cfg,th,saved,stage) for stage in LIMITS}
    for stage,vals in pending.items(): allopts.setdefault(stage,{}).update(vals)
    req['module_options']=allopts
    req['parent_run_id']=run.name
    req['name']=str(saved.get('name','Analysis'))+' · Reanalysis'
    if req['mode']!='Demo':
        q=allopts['Preprocessing'];s=allopts['Scanpy']
        req.update(min_genes=q['min_genes_per_cell'],min_counts=q['min_counts_per_cell'],mt=q['max_pct_counts_mt'],hvg=s['n_top_genes'])
    apply_options(copy.deepcopy(cfg),copy.deepcopy(th),req)
    return req


def module_settings(run,k):
    stage='Preprocessing' if k=='Upstream' else k
    st.subheader('Analysis parameters')
    st.caption(CONSTRAINTS[stage])
    saved=read_json(run/'request.json') if run else {}
    actual_cfg=yaml_read(run/'config.yaml') if run else {}
    actual_th=yaml_read(run/'thresholds.yaml') if run else {}
    base_cfg=yaml_read(ROOT/'configs/default.yaml');base_th=yaml_read(ROOT/'configs/thresholds.yaml')
    cfg=actual_cfg or base_cfg;th=actual_th or base_th
    mode=saved.get('mode','Count matrix')
    defaults=default_options(base_cfg,base_th,stage,mode)
    current=editable_options(actual_cfg,actual_th,saved,stage) if run else {}
    recorded=(actual_th if stage=='Preprocessing' else actual_cfg).get(SECTIONS[stage],{})
    if run:
        with st.expander('Analysis Parameters Used',expanded=False):
            status=read_json(run/'status.json');stage_record=status.get('stages',{}).get(k,{})
            st.caption(f"Experiment: {saved.get('name','Not recorded')} · Run ID: {run.name} · Started: {status.get('started','Not recorded')}")
            st.caption('Stage status: '+str(stage_record.get('status','Not recorded'))+'. Values below are the recorded requested settings, not proof of execution or effective data-dependent counts.')
            if saved.get('parent_run_id'):st.caption('Parent experiment: '+str(saved['parent_run_id']))
            shown=dict(recorded)
            if stage=='GRN':shown['external_requested']=saved.get('grn')
            if stage=='Preprocessing' and saved.get('mode')=='FASTQ':
                shown.update({x:actual_cfg.get('upstream',{}).get(x) for x in ('sample_id','localcores','localmem_gb','transcriptome_ref','library_type')})
            if shown: st.dataframe(pd.DataFrame(param_rows(shown)),hide_index=True,use_container_width=True)
            else:st.info('No saved configuration is available for this stage.')
            metrics=stage_record.get('metrics',{})
            versions={key:value for key,value in metrics.items() if 'version' in key.lower()}
            up=read_json(run/'upstream.json')
            if stage=='Preprocessing' and up.get('tool_versions'):versions.update(up['tool_versions'])
            st.caption('Recorded software versions: '+(json.dumps(versions,default=str) if versions else 'Not captured for this stage.'))
            export={'run_id':run.name,'stage':stage,'request':saved,'configuration':recorded,'recorded_stage_parameters':shown,'recorded_versions':versions,'stage_status':stage_record.get('status')}
            st.download_button('Export parameters (JSON)',json.dumps(export,indent=2,default=str),file_name=f'{run.name}_{stage}_parameters.json',mime='application/json',key=f'v7_export_{stage}_{run.name}')
    else:st.caption('No saved experiment selected. Starting values below are for a real count-matrix analysis; review them for your tissue and design.')
    pending=st.session_state.get('pending_module_options',{})
    draft=pending.get(stage,{})
    suffix=run.name if run else 'new'
    prefix=f'v7_{stage}_{suffix}'
    reset_key=prefix+'_base';rev_key=prefix+'_revision'
    source=st.session_state.get(reset_key)
    initial={**defaults,**current,**draft} if source is None else source
    revision=st.session_state.get(rev_key,0)
    key=lambda f:f'{prefix}_{revision}_{f}'
    baseline={**defaults,**current,**draft}
    def reset_to(values):
        st.session_state[reset_key]=dict(values)
        st.session_state[rev_key]=st.session_state.get(rev_key,0)+1
    with st.expander('Configure Analysis',expanded=False):
        st.caption('Changes are staged for a new experiment. Existing results are read-only.')
        c1,c2=st.columns(2)
        c1.button('Reset to Defaults',key=prefix+'_defaults',on_click=reset_to,args=(defaults,))
        c2.button('Restore Previous Settings',key=prefix+'_restore',disabled=not bool(recorded),on_click=reset_to,args=({**defaults,**current},))
        with st.expander('Parameter guide · effect of changing values'):
            rows=[]
            for field in LIMITS[stage]:
                lower,higher=EFFECTS[field]
                rows.append({'Parameter':param_label(field)[0],'Starting default':param_value(defaults.get(field)),'Lower value':lower,'Higher value':higher})
            st.dataframe(pd.DataFrame(rows),hide_index=True,use_container_width=True)
            st.caption('These are starting values, not universal biological thresholds.')
        result={}
        for field,(lo,hi,integer) in LIMITS[stage].items():
            label,helptext=OPTION_LABELS[field];v=initial.get(field,defaults.get(field,lo));v=min(hi,max(lo,v))
            lower,higher=EFFECTS[field]
            result[field]=st.number_input(label,min_value=int(lo) if integer else float(lo),max_value=int(hi) if integer else float(hi),value=int(v) if integer else float(v),step=1 if integer else (.001 if field in ('fdr_threshold','auc_threshold') else .05),help=f'{PARAM_GUIDE[field]} Lower: {lower} Higher: {higher} Allowed range: {lo}–{hi}.',key=key(field))
        if stage=='DE':result['enable_population_de']=st.checkbox('Also compare within clusters (when sufficient replicates exist)',value=bool(initial.get('enable_population_de',False)),help=EXTRA_LABELS['enable_population_de'][1],key=key('population'))
        if stage=='GRN':
            if mode=='Demo':st.info('Demo mode cannot run external pySCENIC; select real input in Upload data.');result['external_requested']=False
            else:result['external_requested']=st.checkbox('Run actual pySCENIC on real input',value=bool(initial.get('external_requested',False)),help=EXTRA_LABELS['external_requested'][1],key=key('grn'))
        if stage=='Pathways':
            result['activity_method']=st.selectbox('Decoupler scoring method',['zscore','ulm'],index=int(initial.get('activity_method')=='ulm'),help=EXTRA_LABELS['activity_method'][1],key=key('method'))
            result['gene_set_library']=st.selectbox('Pathway library',['builtin_immune_hallmark','local_gmt'],index=int(initial.get('gene_set_library')=='local_gmt'),format_func=lambda x:'Six demonstration gene sets' if x=='builtin_immune_hallmark' else 'Local human GMT',help=EXTRA_LABELS['gene_set_library'][1],key=key('library'))
            result['gene_set_path']=browse_path('Local GMT file (only for local library)',key('gmt'),suffixes=('.gmt',),default=str(initial.get('gene_set_path','') or ''),helptext='Select a human GMT resource with documented source and release.')
            result['gene_set_version']=st.text_input('GMT release/version (only for local library)',value=str(initial.get('gene_set_version','') or ''),help=EXTRA_LABELS['gene_set_version'][1],key=key('version'))
        dirty=any(result.get(f)!=baseline.get(f) for f in result)
        if dirty:st.warning('Unsaved changes. Apply them to the next analysis before leaving this page.')
        elif draft:st.success('Settings saved for the next analysis.')
        else:st.caption('No unsaved changes.')
        allopts={**pending,stage:result}
        error=None
        try:
            trial={**saved,'mode':mode,'module_options':allopts}
            apply_options(copy.deepcopy(cfg),copy.deepcopy(th),trial)
        except Exception as exc:error=str(exc);st.error('Invalid settings: '+error)
        if st.button('Apply to Next Analysis',type='primary',key=prefix+'_save',disabled=bool(error)):
            st.session_state['pending_module_options']=allopts
            st.session_state[reset_key]=dict(result)
            st.rerun()
        if run:
            st.divider();st.markdown('**Reanalyse with New Settings**')
            st.caption('Creates a new run. A completed FASTQ experiment reuses its original Cell Ranger count matrix, so raw QC and alignment are not repeated. All downstream stages are recalculated as applicable; stage-only caching is not implemented. Upstream reports remain in the parent experiment.')
            next_req=None
            try:
                if not error:next_req=reanalysis_request(run,saved,actual_cfg,actual_th,allopts)
            except (ValueError,OSError,KeyError) as exc:st.caption('Reanalysis unavailable: '+str(exc))
            busy=any(state_alive(p) for p in RUNS.iterdir() if p.is_dir())
            if busy:st.info('Another local analysis is still running.')
            confirmed=st.checkbox('I confirm the input, settings and permitted workstation resources for this new run.',key=prefix+'_confirm')
            if st.button('Reanalyse with New Settings',key=prefix+'_run',disabled=not (next_req and confirmed and not busy and not error)):
                # Recheck worker state before submitting; the runner retains all normal validation.
                if any(state_alive(p) for p in RUNS.iterdir() if p.is_dir()):st.error('Another analysis is active.')
                else:
                    st.session_state['pending_module_options']=allopts
                    submit(next_req)
    if stage in st.session_state.get('pending_module_options',{}):st.caption('Saved settings will override overlapping inputs for the next analysis only.')



def html_report(run,stages,keys):
    req=read_json(run/'request.json');s=read_json(run/'status.json');cfg=yaml_read(run/'config.yaml');th=yaml_read(run/'thresholds.yaml')
    parts=['<!doctype html><html lang="en"><meta charset="utf-8"><title>Single-cell analysis report</title><style>body{font:16px system-ui;max-width:1000px;margin:35px auto;padding:20px;color:#17334b}h1,h2{color:#087e8b}img{max-width:100%;height:auto}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f0f5f8;padding:12px}section{border-top:1px solid #dce7ef;margin-top:22px;padding-top:15px} @media print{img{max-height:650px;object-fit:contain}h2,h3{break-after:avoid}}</style><h1>Single-cell RNA-seq analysis report</h1>']
    parts.append(REPORT_CREDIT_HTML)
    parts.append('<p>Experiment: '+escape(str(req.get('name','Analysis')))+'<br>Run ID: '+escape(run.name)+'<br>Input mode: '+escape(str(req.get('mode','Unknown')))+'<br>Recorded run status: '+escape(str(s.get('state','PENDING')))+'<br>Started: '+escape(str(s.get('started','—')))+'<br>Ended: '+escape(str(s.get('ended','—')))+'</p>')
    if req.get('parent_run_id'):parts.append('<p>Parent experiment: '+escape(str(req['parent_run_id']))+'</p>')
    if req.get('alignment_source_run_id'):parts.append('<p>Reused alignment from: '+escape(str(req['alignment_source_run_id']))+'; upstream reports remain with the source experiment.</p>')
    if req.get('mode')=='Demo':parts.append('<p><strong>Synthetic demonstration: not real sequencing. GRN is an approximation.</strong></p>')
    parts.append('<p>Research prototype. Review scientific limitations and quality gates before interpretation.</p>')
    for k in keys:
        v=stages.get(k,{});status=v.get('status','PENDING');parts.append('<section><h2>'+escape(STAGE_LABELS[k])+' — '+escape(str(status))+'</h2><p>'+escape(str(v.get('detail','No validated result.')))+'</p>')
        section='Preprocessing' if k=='Upstream' else k
        if section in SECTIONS:
            settings=(th if section=='Preprocessing' else cfg).get(SECTIONS[section],{})
            if k=='Upstream':settings={'cellranger_and_qc':cfg.get('upstream',{}),'scanpy_cell_filtering':settings}
            if k=='Upstream':
                rows=param_rows(settings['cellranger_and_qc'])+param_rows(settings['scanpy_cell_filtering'])
            else:rows=param_rows(settings)
            parts.append('<h3>Recorded settings</h3><table style="width:100%;border-collapse:collapse"><thead><tr><th>Parameter</th><th>Value used</th><th>Purpose</th></tr></thead><tbody>'+''.join('<tr>'+''.join('<td style="border:1px solid #dce7ef;padding:8px;overflow-wrap:anywhere">'+escape(str(row[col]))+'</td>' for col in ('Parameter','Value used','Purpose'))+'</tr>' for row in rows)+'</tbody></table>')
        if status in VALID:
            for fn,title,meaning in PLOTS.get(k,[]):
                path=run/'plots'/fn
                if path.is_file() and path.stat().st_size<=10_000_000:
                    parts.append('<h3>'+escape(title)+'</h3><img alt="'+escape(title,quote=True)+'" src="data:image/png;base64,'+base64.b64encode(path.read_bytes()).decode()+'"><p>'+escape(meaning)+'</p>')
            names=[x for x in TABLES.get(k,[]) if (run/'tables'/x).is_file()]
            if names:parts.append('<p>Available result tables: '+escape(', '.join(names))+' (download from dashboard).</p>')
        parts.append('</section>')
    return ('\n'.join(parts)+'</html>').encode()

def report_button(run,stages,keys,label):
    if any(stages.get(k,{}).get('status') in VALID|{'FAIL','SKIPPED'} for k in keys):
        st.download_button(label,html_report(run,stages,keys),file_name=run.name+'_'+('_'.join(keys) if len(keys)==1 else 'full_report')+'.html',mime='text/html',key='html_report_'+run.name+'_'+'_'.join(keys))
    else:st.caption('Report available after this stage records a result.')


@st.fragment(run_every=5)
def watch_experiments():
    with lock(RUNS):
        items=managed_runs(RUNS)
        for p in items: reconcile(p)
    st.caption('Live experiment status (updates every 5 seconds)')
    st.dataframe(pd.DataFrame([{'Run ID':p.name,'Name':read_json(p/'request.json').get('name','Analysis'),'Mode':read_json(p/'request.json').get('mode','Unknown'),'Status':read_json(p/'status.json').get('state','STARTING')} for p in items]),hide_index=True)


def experiment_management(run):
    st.header('Experiment Management')
    if st.session_state.get('_management_message'): st.success(st.session_state.pop('_management_message'))
    watch_experiments()
    items=managed_runs(RUNS)
    if not items: st.info('No saved experiments.'); return
    st.info('Choose the exact Run ID below. The table above is read-only.')
    target_id=st.selectbox('Experiment to manage',[None]+[p.name for p in items],key='manage_target_v2')
    if target_id:
        target=RUNS/target_id
        req=read_json(target/'request.json')
        st.write('Selected experiment:',req.get('name','Analysis'),req.get('mode','Unknown'),target_id)
        if st.button('Stop Analysis',key='stop_'+target_id,disabled=not state_alive(target)):
            try:
                done=stop(RUNS,target)
                st.session_state['_management_message']='Stopped '+target_id if done else 'Termination requested; processes still active.'
                st.rerun()
            except (OSError,ValueError) as exc: st.error(str(exc))
        typed=st.text_input('Type the exact Run ID to confirm removal',key='confirm_remove_'+target_id)
        if st.button('Delete Experiment',key='remove_'+target_id,disabled=True):
            try:
                delete(RUNS,[target]);st.session_state['_management_message']='Moved to recovery folder: '+target_id;st.rerun()
            except (OSError,ValueError) as exc: st.error(str(exc))
    st.warning('Deletion is temporarily disabled until live selection verification is complete.')
    typed_all=st.text_input('Type DELETE ALL to remove all listed experiments',key='confirm_all_v2_'+','.join(p.name for p in items))
    if st.button('Delete All Previous Results',disabled=True):
        try:
            delete(RUNS,items);st.session_state['_management_message']='All listed experiments moved to recovery folder.';st.rerun()
        except (OSError,ValueError) as exc: st.error(str(exc))


def render():
    st.markdown('''<style>
.stApp{background:#f6f9fc;color:#17334b}
[data-testid="stSidebar"]{background:#edf5fa;border-right:1px solid #dce8ef}
.block-container{max-width:1180px;padding-top:1.8rem;padding-bottom:3rem}
[data-testid="stMetric"]{background:white;border:1px solid #dbe7ed;border-radius:12px;padding:14px;box-shadow:0 2px 9px #19344a08}
[data-testid="stMetricValue"]{font-size:1.7rem;white-space:nowrap}
h1,h2,h3{color:#153951}
.studio-hero{background:linear-gradient(115deg,#e1f3f4,#e9f2fc);padding:20px 24px;border:1px solid #d2e5eb;border-radius:14px;margin-bottom:14px;animation:studioEnter .32s ease-out}
.studio-hero h1{color:#153951;font-size:clamp(1.45rem,3vw,2.15rem);margin:0;line-height:1.2;letter-spacing:-.025em}
.studio-hero p{color:#456278;margin:.45rem 0 0;font-size:.92rem}
.workflow-row{display:flex;align-items:center;justify-content:space-between;gap:12px;background:white;border:1px solid #dce7ed;border-radius:9px;padding:10px 14px;margin-bottom:5px;transition:box-shadow .18s ease,border-color .18s ease}
.workflow-row:hover{border-color:#80bdc3;box-shadow:0 3px 10px #123f5510}
.stage-chip{padding:5px 10px;border-radius:6px;font-size:.78rem;font-weight:700;white-space:nowrap;border:1px solid transparent}
.stage-chip.ok{background:#e5f5ea;color:#17623a;border-color:#c8e6d3}
.stage-chip.warn{background:#fff4dc;color:#885500;border-color:#eedba8}
.stage-chip.bad{background:#fde8e8;color:#9b2727;border-color:#f1bdbd}
.stage-chip.neutral{background:#e9eef5;color:#41576b;border-color:#d9e2ed}
[data-testid="stSidebar"] [role="radiogroup"]{gap:4px}
[data-testid="stSidebar"] [role="radiogroup"] label{padding:7px 8px;border-radius:7px;transition:background .18s ease}
[data-testid="stSidebar"] [role="radiogroup"] label:hover{background:#dcecf2}
[data-testid="stImage"] img{border:1px solid #dce5ef;border-radius:10px;background:white}
.stButton button,.stDownloadButton button{transition:box-shadow .18s ease,transform .18s ease}
.stButton button:hover,.stDownloadButton button:hover{box-shadow:0 3px 9px #15395120;transform:translateY(-1px)}
@keyframes studioEnter{from{opacity:0;transform:translateY(5px)}to{opacity:1;transform:translateY(0)}}
@media(prefers-reduced-motion:reduce){*,*::before,*::after{animation:none!important;transition:none!important;transform:none!important}}
@media print{.studio-hero{animation:none}.workflow-row{break-inside:avoid}}
</style><div class="studio-hero"><h1>Automated Single Cell Analysis Studio</h1><p>From sequencing reads to biological insight</p></div>''',unsafe_allow_html=True)
    lab_brand(st.sidebar)
    if 'next_screen' in st.session_state:st.session_state['module_screen']=st.session_state.pop('next_screen')
    if st.session_state.get('module_screen') not in NAV:st.session_state['module_screen']='Dashboard'
    choice=st.sidebar.radio('Modules',NAV,key='module_screen')
    with lock(RUNS):
        all_runs=managed_runs(RUNS)
        for p in all_runs: reconcile(p)
    dirs=[p.name for p in all_runs]
    run=None
    desired=st.session_state.pop('next_run',None)
    picker='run_picker_v3'

    if desired in dirs:
        st.session_state[picker]=desired
    elif st.session_state.get(picker) not in dirs:
        st.session_state[picker]=None

    selected=st.sidebar.selectbox(
        'Active experiment (Run ID)',
        [None]+dirs,
        key=picker,
        format_func=lambda x: x if x else 'No experiment selected'
    )

    if selected in dirs:
        run=RUNS/selected
        saved_req=read_json(run/'request.json')
        st.sidebar.caption(
            str(saved_req.get('name','Analysis'))+' · '+
            str(saved_req.get('mode','Unknown'))
        )
        st.session_state['run_selected']=selected
    else:
        st.session_state.pop('run_selected',None)
        st.sidebar.caption('No experiment selected.')

    st.sidebar.button(
        'Refresh experiment list',
        key='manual_refresh_v3'
    )
    st.sidebar.caption(
        'Select a saved experiment to view its results, '
        'or start a new analysis from Upload data.'
    )
    if choice==NAV[8]:
        experiment_management(run); return
    if choice==NAV[1]:
        new_analysis()
        theory('Input')
        return
    if run is None:
        if choice in MODULE_PAGES:
            k=MODULE_PAGES[choice]
            st.header(choice);purpose(k);module_settings(None,k);st.info('No analysis selected. Start in Upload data to generate results.');theory(k);return
        if choice==NAV[7]:
            st.header('Reports');purpose('Reports');st.info('No analysis selected. Start an experiment to generate reports.');theory('Reports');return
        st.header('Dashboard');purpose('Dashboard');credits();workflow_animation()
        st.info('Choose 01 · Upload data to start a new experiment. Results will appear in the corresponding module pages.');theory('Dashboard');return
    if choice==NAV[0]:
        st.header('Dashboard');purpose('Dashboard');credits();workflow_animation()
    stages,alive=run_context(run)
    if choice==NAV[0]:
        overview(stages)
        watch_experiments()
        report_button(run,stages,list(STAGE_LABELS),'Download analysis overview (HTML)')
        theory('Dashboard')
    elif choice==NAV[7]:report_results(run,alive);theory('Reports')
    elif choice==NAV[2]:upstream_results(run,stages);theory('Upstream')
    else:
        k=MODULE_PAGES[choice]
        stage_results(run,stages,k);theory(k)

st.navigation([st.Page(render,title='Analysis Studio',default=True)]).run()
