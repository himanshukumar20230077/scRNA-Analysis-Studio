"""Read-only public V7 presentation. All outputs are precomputed synthetic artifacts."""
from pathlib import Path
import json, base64, sys
from html import escape
import pandas as pd
import yaml
import streamlit as st
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cloud_presentation import lab_brand, credits, workflow_animation, purpose, theory, REPORT_CREDIT_HTML
ROOT=Path(__file__).resolve().parent
RUNS=ROOT/'public_results'
st.set_page_config(page_title='Automated Single Cell Analysis Studio',page_icon='🧬',layout='wide')

def state_alive(run):
    return False

LIMITS = {
 'Preprocessing': {'min_genes_per_cell':(1,8000,True),'max_genes_per_cell':(1,100000,True),'min_counts_per_cell':(1,1000000,True),'min_cells_per_gene':(1,10000,True),'max_pct_counts_mt':(0,100,False)},
 'Scanpy': {'n_top_genes':(3,10000,True),'n_pcs':(2,100,True),'n_neighbors':(2,100,True),'clustering_resolution':(.05,3,False),'top_n_markers_per_cluster':(1,50,True)},
 'DE': {'fdr_threshold':(.001,.25,False),'log2fc_threshold':(.01,10,False)},
 'GRN': {'num_workers':(1,8,True),'auc_threshold':(.001,.1,False),'nes_threshold':(3,10,False)},
 'Pathways': {'permutation_num':(100,10000,True),'min_pathway_size':(3,1000,True),'max_pathway_size':(3,5000,True),'fdr_threshold':(.001,.25,False)},
}

SECTIONS={'Preprocessing':'gateway_2_scanpy_qc','Scanpy':'scanpy_analysis','DE':'differential_expression','GRN':'grn_pyscenic','Pathways':'pathway_analysis'}

PLOTS={
 'Scanpy': [('01_qc_metrics_violin.png','Cell quality distributions','Genes detected = number of expressed genes per cell. UMI counts approximate captured RNA molecules. Mitochondrial UMI percentage can flag stressed cells; the dashed lines are configured cutoffs, not universal biological rules.'),('02_qc_counts_vs_genes_scatter.png','Sequencing complexity','Each dot is a cell; position shows UMI depth and genes detected. Colour shows mitochondrial percentage. Outliers warrant review.'),('03_highly_variable_genes.png','Highly variable genes (HVGs)','Genes with unusually variable expression help distinguish cell states. They are used for dimensionality reduction; not all are differentially expressed.'),('04_umap_clusters_and_annotations.png','Cell landscape (UMAP)','Each dot represents a cell; nearby dots have similar expression patterns in the embedding. Leiden clusters are computational groups, not confirmed cell types; axes have no physical units.'),('05_cluster_markers_heatmap.png','Cluster marker genes','Rows are clusters, columns are genes. Colour shows mean normalized log expression. Markers suggest cell identity but need expert validation.')],
 'DE':[('06_differential_expression_volcano.png','Differential expression','Horizontal axis is log2 fold change (positive = higher in selected treatment); vertical axis is minus log10 FDR-adjusted p-value. The exploratory pseudobulk test compares independent samples or matched donors, not individual cells as replicates.')],
 'GRN':[('07_regulon_activity_heatmap.png','Regulatory network activity','A transcription factor can regulate genes; a regulon is a computationally inferred target set. AUCell measures enrichment of target genes in each cell. Demo co-expression scoring is NOT pySCENIC or actual AUCell. Inference does not establish causality.')],
 'Pathways':[('08_pathway_enrichment_barplot.png','Over-representation analysis (ORA)','ORA asks whether significant up/down genes are overrepresented in a gene set relative to the tested background. Longer bars mean smaller adjusted p-values; the dashed line is the configured FDR cutoff.'),('10_pathway_gsea_nes.png','Gene set enrichment analysis (GSEA)','NES is a normalized enrichment score: positive or negative indicates enrichment toward the top or bottom of the signed DE ranking. Check FDR in the table before interpreting significance. A zero permutation estimate is not an exact zero probability.'),('09_pathway_activity_heatmap.png','Decoupler pathway activity','Colour summarizes inferred gene-set enrichment per cluster. Positive scores indicate relative enrichment, not proof of pathway activation. Cell scores are descriptive, not independent donor-level significance.')]
}

TABLES={'Scanpy':['cluster_marker_genes.csv','highly_variable_genes.csv'],'DE':['differential_expression_results.csv','population_de_results.csv','population_de_status.csv'],'GRN':['grn_tf_target_adjacencies.csv','grn_regulon_membership.csv','regulon_auc_activity_matrix.csv'],'Pathways':['pathway_enrichment_ora.csv','pathway_enrichment_gsea.csv','pathway_activity_scores.csv','pathway_activity_network.csv','pathway_activity_pvalues.csv','pathway_gsea_ranking.csv']}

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

STAGE_LABELS = {'Input':'Input validation','Upstream':'FASTQ & alignment','Scanpy':'Downstream Analysis','DE':'Differential expression','GRN':'Regulatory networks','Pathways':'Pathway analysis'}

VALID = {'PASS','WARNING'}

NAV = ['Dashboard','01 · Upload data','02 · Preprocessing','03 · Downstream Analysis','04 · Differential Expression','05 · Gene Regulatory Networks','06 · Pathway Analysis','07 · Reports']

MODULE_PAGES = {NAV[2]:'Upstream',NAV[3]:'Scanpy',NAV[4]:'DE',NAV[5]:'GRN',NAV[6]:'Pathways'}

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
 'Preprocessing':'Select the FASTQ directory, reference, CPU and RAM in Upload data. FASTQ requires a compatible human 10x library, paired R1/R2, an extracted transcriptome, installed tools and dataset-specific free disk (500 GB for small PBMC test, otherwise 1.5 TB). Raw sequencing QC cannot be disabled for FASTQ. Cell filters below are applied by Scanpy, not Cell Ranger. Thresholds are dataset-dependent.',
 'Scanpy':'Raw nonnegative integer counts; at least 30 retained cells and 15 genes under current gateway defaults. Dense limit: 50 million entries. Clusters are not validated cell types; no automatic doublet correction.',
 'DE':'Condition comparison requires genuine independent samples or matched donors; single-sample FASTQ is skipped. Welch/paired pseudobulk tests are exploratory, not batch-adjusted. Choose comparison groups and design in Upload data.',
 'GRN':'Demo uses a clearly labelled approximation. Real mode requires human TF, ranking and motif references and the separate pySCENIC environment. No fallback on external failure. Inferred networks do not prove causality.',
 'Pathways':'Human gene symbols and valid gene-set overlap required. ORA/GSEA require valid condition DE; otherwise only descriptive Decoupler activity runs. Built-in six sets are demonstration resources, not comprehensive. Per-cell activity is not donor-level evidence.'}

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

def read_json(p):
    try:return json.loads(p.read_text())
    except (OSError,ValueError):return {}

def download(p,label=None):
    if p.is_file():
        if p.stat().st_size<=50_000_000:st.download_button(label or f'Download {p.name}',p.read_bytes(),file_name=p.name,key=str(p)+":"+str(label or ""))
        else:st.caption(f'Large output saved on workstation: {p}')

def format_instructions():
    with st.expander('ⓘ Input formats & selection instructions',expanded=False):
        topic=st.selectbox('Choose a file type to learn how to use it',[x[0] for x in INPUT_GUIDE],key='input_guide_topic')
        st.write(dict(INPUT_GUIDE)[topic])
        st.caption('In the workstation edition, data are selected from approved lab folders. This public preview does not open or upload files.')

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
    if k=='Scanpy':st.caption('Processed AnnData is retained on the workstation; public figures and tables are available above.')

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
    st.info('Use the sidebar to open each module and its graphs. Preview the input workflow in Upload data; actual experiments run on the workstation. Reports and downloads have their own page.')

def yaml_read(path):
    try:return yaml.safe_load(path.read_text()) or {}
    except (OSError,ValueError,yaml.YAMLError):return {}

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

def render():
    st.markdown('''<style>


.block-container{max-width:1180px;padding-top:1.8rem;padding-bottom:3rem}
[data-testid="stMetric"]{border:1px solid #dbe7ed;border-radius:12px;padding:14px;box-shadow:0 2px 9px #19344a08}
[data-testid="stMetricValue"]{font-size:1.7rem;white-space:nowrap}

.studio-hero{background:linear-gradient(115deg,#e1f3f4,#e9f2fc);padding:20px 24px;border:1px solid #d2e5eb;border-radius:14px;margin-bottom:14px;animation:studioEnter .32s ease-out}
.studio-hero h1{color:#153951;font-size:clamp(1.45rem,3vw,2.15rem);margin:0;line-height:1.2;letter-spacing:-.025em}
.studio-hero p{color:#456278;margin:.45rem 0 0;font-size:.92rem}
.workflow-row{color:#17334b;display:flex;align-items:center;justify-content:space-between;gap:12px;background:white;border:1px solid #dce7ed;border-radius:9px;padding:10px 14px;margin-bottom:5px;transition:box-shadow .18s ease,border-color .18s ease}
.workflow-row:hover{border-color:#80bdc3;box-shadow:0 3px 10px #123f5510}
.stage-chip{padding:5px 10px;border-radius:6px;font-size:.78rem;font-weight:700;white-space:nowrap;border:1px solid transparent}
.stage-chip.ok{background:#e5f5ea;color:#17623a;border-color:#c8e6d3}
.stage-chip.warn{background:#fff4dc;color:#885500;border-color:#eedba8}
.stage-chip.bad{background:#fde8e8;color:#9b2727;border-color:#f1bdbd}
.stage-chip.neutral{background:#e9eef5;color:#41576b;border-color:#d9e2ed}
[data-testid="stSidebar"] [role="radiogroup"]{gap:4px}
[data-testid="stSidebar"] [role="radiogroup"] label{padding:7px 8px;border-radius:7px;transition:background .18s ease}

[data-testid="stImage"] img{border:1px solid #dce5ef;border-radius:10px;background:white}
.stButton button,.stDownloadButton button{transition:box-shadow .18s ease,transform .18s ease}
.stButton button:hover,.stDownloadButton button:hover{box-shadow:0 3px 9px #15395120;transform:translateY(-1px)}
@keyframes studioEnter{from{opacity:0;transform:translateY(5px)}to{opacity:1;transform:translateY(0)}}
@media(prefers-reduced-motion:reduce){*,*::before,*::after{animation:none!important;transition:none!important;transform:none!important}}
@media print{.studio-hero{animation:none}.workflow-row{break-inside:avoid}}
</style><div class="studio-hero"><h1>Automated Single Cell Analysis Studio</h1><p>From sequencing reads to biological insight</p></div>''',unsafe_allow_html=True)
    st.info('Public demonstration · Precomputed synthetic results. Actual analysis runs on the lab workstation. No connection to private laboratory files or services.')
    lab_brand(st.sidebar)
    if 'next_screen' in st.session_state:st.session_state['module_screen']=st.session_state.pop('next_screen')
    if st.session_state.get('module_screen') not in NAV:st.session_state['module_screen']='Dashboard'
    choice=st.sidebar.radio('Modules',NAV,key='module_screen')
    dirs=sorted([p.name for p in RUNS.iterdir() if p.is_dir() and (p/'request.json').is_file()],reverse=True)
    run=None
    if dirs:
        desired=st.session_state.pop('next_run',None)
        if desired in dirs:st.session_state['active_run_picker']=desired
        if st.session_state.get('active_run_picker') not in dirs:
            saved=st.session_state.get('run_selected');st.session_state['active_run_picker']=saved if saved in dirs else dirs[0]
        selected=st.sidebar.selectbox('Active experiment',dirs,key='active_run_picker',format_func=lambda n: str(read_json(RUNS/n/'request.json').get('name','Analysis'))+' · '+n)
        st.session_state['run_selected']=selected;run=RUNS/selected
    st.sidebar.caption('All modules and reports use the selected analysis run. Read-only public experiment. No computation on this server.')
    if choice==NAV[1]:
        new_analysis()
        if run:
            st.divider();st.subheader('Selected experiment: input validation');st.caption(run.name)
            input_stages=read_json(run/'status.json').get('stages',{})
            stage_status(input_stages,'Input')
            report_button(run,input_stages,['Input'],'Download input validation report (HTML)')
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
        report_button(run,stages,list(STAGE_LABELS),'Download analysis overview (HTML)')
        theory('Dashboard')
    elif choice==NAV[7]:report_results(run,alive);theory('Reports')
    elif choice==NAV[2]:upstream_results(run,stages);theory('Upstream')
    else:
        k=MODULE_PAGES[choice]
        stage_results(run,stages,k);theory(k)

def new_analysis():
    st.header('Upload data & start analysis')
    purpose('Input')
    st.info('Public interface preview. All scientific execution and file selection take place on the lab workstation. No files are uploaded here.')
    mode=st.radio('Input source',['Demo','FASTQ','Count matrix'],horizontal=True,key='public_input_source')
    format_instructions()
    st.text_input('Experiment name',value='Synthetic PBMC demonstration' if mode=='Demo' else 'PBMC experiment',key='public_name_'+mode)
    if mode=='Demo':
        st.success('A precomputed synthetic experiment is available. It contains artificial counts and six simulated biological samples.')
        if st.button('View saved demo analysis',type='primary'):
            st.session_state['next_screen']='Dashboard';st.rerun()
    else:
        if mode=='FASTQ':
            st.selectbox('FASTQ file type (browse preview)',['All supported FASTQ formats','Compressed FASTQ (.fastq.gz / .fq.gz)','Uncompressed FASTQ (.fastq / .fq)'])
            st.text_input('FASTQ directory',placeholder='Select on workstation',disabled=True)
            st.text_input('Sample prefix (one library per run)',placeholder='Detected on workstation',disabled=True)
            st.text_input('Cell Ranger transcriptome reference directory',placeholder='Select on workstation',disabled=True)
            st.selectbox('Library type (confirm actual assay)',['10x_3prime_v3','10x_3prime_v2','10x_3prime_v4','10x_5prime_v2','10x_5prime_v3'])
            a,b=st.columns(2);a.number_input('Cell Ranger CPU threads',8,32,8);b.number_input('Cell Ranger RAM (GB)',16,128,32)
        else:
            st.selectbox('Count matrix file type',['CSV table','TSV / TXT table','AnnData (H5AD)','10x HDF5 (H5)','10x MEX folder'])
            st.text_input('Count matrix location',placeholder='Select on workstation',disabled=True)
            st.text_input('Sample ID (if no metadata)','Sample_01')
            st.text_input('Metadata file',placeholder='Select on workstation',disabled=True)
            st.text_input('H5AD raw counts layer','counts')
            st.checkbox('Compare conditions using biological replicates',disabled=True)
        st.text_input('Condition label (single-sample input)','Unspecified')
        st.checkbox('Run actual pySCENIC (optional, may take substantial time)',disabled=True)
        with st.expander('Quality control settings · adjust for tissue and depth'):
            a,b=st.columns(2);a.number_input('Min genes / cell',1,8000,200);b.number_input('Min UMIs / cell',1,1000000,500)
            a,b=st.columns(2);a.number_input('Max mitochondrial %',0.,100.,20.);b.number_input('HVG count',3,10000,2000)
        st.button('Start analysis',type='primary',disabled=True)
        st.caption('Workstation-only control. The public application has no access to the laboratory network, files or execution workers.')

def upstream_results(run,stages):
    st.header('Preprocessing · sequencing quality & alignment')
    purpose('Upstream')
    module_settings(run,'Upstream')
    report_button(run,stages,['Upstream'],'Download preprocessing report (HTML)')
    stage_status(stages,'Upstream')
    st.info('The selected synthetic experiment starts from counts. It does not perform raw sequencing QC or alignment.')
    up=read_json(run/'upstream.json')
    for key,title in [('fastqc_status','FastQC'),('multiqc_status','MultiQC'),('cellranger_status','Cell Ranger')]:
        st.write(f"**{title}:** {up.get(key,'NOT PERFORMED')}")
    st.divider();st.subheader('Recorded workstation benchmark · public human PBMC dataset')
    st.caption('Historical real-data run (4 December 2026), separate from the synthetic demonstration. Only aggregate results are shown; no raw reads, private paths, logs or personal metadata are published.')
    st.table(pd.DataFrame({'Metric':['Estimated cells','Sequencing reads','Mean reads per cell','Median genes per cell','Valid barcodes','Valid UMIs','Sequencing saturation','Retained cells','Leiden clusters'], 'Recorded value':['1,222','66,601,887','54,502','3,238','97.4%','99.9%','70.8%','1,171','14']}))
    st.caption('FastQC, MultiQC and Cell Ranger completed on the workstation with QC warnings. A single-donor input does not establish condition-level differential expression.')

def module_settings(run,k):
    stage='Preprocessing' if k=='Upstream' else k
    st.subheader('Analysis parameters')
    st.caption(CONSTRAINTS[stage])
    saved=read_json(run/'request.json') if run else {}
    actual_cfg=yaml_read(run/'config.yaml') if run else {}
    actual_th=yaml_read(run/'thresholds.yaml') if run else {}
    base_cfg=yaml_read(ROOT/'public_config/default.yaml');base_th=yaml_read(ROOT/'public_config/thresholds.yaml')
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

    suffix=run.name if run else 'new'
    prefix=f'public_{stage}_{suffix}'
    reset_key=prefix+'_base'; rev_key=prefix+'_revision'; preview_key=prefix+'_preview'
    baseline={**defaults,**current}
    saved_preview=st.session_state.get(preview_key,baseline)
    initial=st.session_state.get(reset_key,saved_preview)
    revision=st.session_state.get(rev_key,0)
    key=lambda f:f'{prefix}_{revision}_{f}'
    def reset_to(values):
        st.session_state[reset_key]=dict(values)
        st.session_state[rev_key]=st.session_state.get(rev_key,0)+1
    with st.expander('Configure Analysis',expanded=False):
        st.caption('Interactive parameter preview only. Changes are stored in this browser session, never used to recompute the saved results.')
        c1,c2=st.columns(2)
        c1.button('Reset to Defaults',key=prefix+'_defaults',on_click=reset_to,args=(defaults,))
        c2.button('Restore Previous Settings',key=prefix+'_restore',on_click=reset_to,args=(baseline,))
        with st.expander('Parameter guide · effect of changing values'):
            st.dataframe(pd.DataFrame([{'Parameter':param_label(f)[0],'Starting default':param_value(defaults.get(f)),'Lower value':EFFECTS[f][0],'Higher value':EFFECTS[f][1]} for f in LIMITS[stage]]),hide_index=True,use_container_width=True)
            st.caption('These are starting values, not universal biological thresholds.')
        result={}
        for field,(lo,hi,integer) in LIMITS[stage].items():
            label,_=OPTION_LABELS[field];v=min(hi,max(lo,initial.get(field,defaults.get(field,lo))))
            lower,higher=EFFECTS[field]
            result[field]=st.number_input(label,min_value=int(lo) if integer else float(lo),max_value=int(hi) if integer else float(hi),value=int(v) if integer else float(v),step=1 if integer else (.001 if field in ('fdr_threshold','auc_threshold') else .05),help=f'{PARAM_GUIDE[field]} Lower: {lower} Higher: {higher}',key=key(field))
        if stage=='DE':result['enable_population_de']=st.checkbox('Also compare within clusters (when sufficient replicates exist)',value=bool(initial.get('enable_population_de',False)),key=key('population'))
        if stage=='GRN':
            st.checkbox('Run actual pySCENIC on real input',disabled=True,key=key('external'));result['external_requested']=False
        if stage=='Pathways':
            result['activity_method']=st.selectbox('Decoupler scoring method',['zscore','ulm'],index=int(initial.get('activity_method')=='ulm'),key=key('method'))
            st.selectbox('Pathway library',['Six demonstration gene sets','Local human GMT (workstation only)'],disabled=True,key=key('library'))
            st.text_input('Local GMT file (only for local library)',disabled=True,key=key('gmt'))
            st.text_input('GMT release/version (only for local library)',disabled=True,key=key('version'))
            result['gene_set_library']='builtin_immune_hallmark';result['gene_set_path']='';result['gene_set_version']=''
        dirty=any(result.get(f)!=saved_preview.get(f) for f in result)
        if dirty:st.warning('Unsaved preview changes.')
        else:st.caption('No unsaved preview changes.')
        error=None
        if stage=='Preprocessing' and result['min_genes_per_cell']>result['max_genes_per_cell']:error='Minimum genes cannot exceed maximum genes.'
        if stage=='Pathways' and result['min_pathway_size']>result['max_pathway_size']:error='Minimum pathway size cannot exceed maximum.'
        if error:st.error(error)
        if st.button('Apply to Next Analysis · preview only',key=prefix+'_save',type='primary',disabled=bool(error)):
            st.session_state[preview_key]=dict(result);st.session_state[reset_key]=dict(result);st.rerun()
        st.download_button('Export preview settings (JSON)',json.dumps({'stage':stage,'mode':'preview_only','parameters':result},indent=2),file_name=stage+'_preview.json',mime='application/json',key=prefix+'_preview_dl')
        st.divider();st.markdown('**Reanalyse with New Settings**')
        st.caption('Actual reanalysis, including reuse of Cell Ranger output, is available only on the lab workstation.')
        st.button('Reanalyse with New Settings',key=prefix+'_run',disabled=True)


# Integrate archived real PBMC analysis results
sys.path.insert(0, str(ROOT.parent))

from real_pbmc_snapshot import install

install(globals())

render()
