"""Presentation-only lab branding and scientific help. No analysis side effects."""
from pathlib import Path
import base64
import streamlit as st

ASSETS = Path(__file__).resolve().parent / 'studio_assets'
LOGO_URL = 'https://www.mnnit.ac.in/icbma2021/img/sections-background/mnnitlogo.png'
LAB = 'BIOINFORMATICS LAB'
DEPARTMENT = 'Department of Biotechnology, MNNIT Allahabad,Prayagraj, INDIA'


def logo_src():
    for name, mime in [('mnnit_logo.png','image/png'), ('mnnit_logo.jpg','image/jpeg')]:
        p=ASSETS/name
        if p.is_file() and 0 < p.stat().st_size <= 5_000_000:
            return 'data:'+mime+';base64,'+base64.b64encode(p.read_bytes()).decode('ascii')
    return LOGO_URL


def lab_brand(target=st):
    target.markdown(f'''<div style="display:flex;align-items:center;gap:12px;padding:4px 0 13px;border-bottom:1px solid #cddfe6;margin-bottom:10px">
    <img src="{logo_src()}" alt="MNNIT logo" style="width:clamp(48px,6vw,76px);height:auto;flex-shrink:0;object-fit:contain">
    <div style="min-width:0"><div style="font-size:.98rem;font-weight:800;letter-spacing:.025em;color:#153951">{LAB}</div>
    <div style="font-size:.78rem;line-height:1.35;color:#456278;margin-top:4px">{DEPARTMENT}</div></div></div>''',unsafe_allow_html=True)


def credits():
    # The mapping follows the user-provided filenames; photographs are not identified by appearance.
    members=(
        ('Faculty Supervisor','Dr. ASHUTOSH MANI','(Associate Professor)','team_faculty.webp'),
        ('Research guidance · PhD scholar','Ashish Kumar','','team_research.webp'),
        ('Project developer','Himanshu Kumar','','team_developer.webp'),
    )
    cards=[]
    for role,name,detail,filename in members:
        p=ASSETS/filename
        portrait=''
        if p.is_file():
            data=base64.b64encode(p.read_bytes()).decode('ascii')
            portrait=f'<img src="data:image/webp;base64,{data}" alt="{name}" class="studio-team-portrait">'
        subtitle=f'<div class="studio-team-detail">{detail}</div>' if detail else ''
        cards.append(f'<div class="studio-team-member">{portrait}<div class="studio-team-text"><div class="studio-team-role">{role}</div><div class="studio-team-name">{name}</div>{subtitle}</div></div>')
    style='''<style>
    .studio-team{background:#fff;border:1px solid #dce7ed;border-radius:14px;padding:18px 20px;margin:8px 0 18px}
    .studio-team-heading{font-size:.76rem;letter-spacing:.10em;font-weight:800;color:#087e8b;margin-bottom:14px}
    .studio-team-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,240px),1fr));gap:12px}
    .studio-team-member{display:flex;align-items:center;gap:13px;min-width:0;padding:12px;border:1px solid #e2ecf0;border-radius:12px;background:#f8fbfd}
    .studio-team-portrait{width:76px;height:76px;aspect-ratio:1/1;object-fit:cover;object-position:center;border-radius:50%;border:2px solid #c0dfe1;flex-shrink:0}
    .studio-team-text{min-width:0}.studio-team-role{font-size:.75rem;color:#526b7d;line-height:1.3;margin-bottom:5px}
    .studio-team-name{font-weight:800;color:#153951;font-size:.98rem;line-height:1.3;overflow-wrap:anywhere}
    .studio-team-detail{font-size:.78rem;color:#456278;margin-top:3px}
    @media(max-width:600px){.studio-team-portrait{width:64px;height:64px}.studio-team{padding:14px}}
    </style>'''
    st.markdown(style+'<div class="studio-team"><div class="studio-team-heading">PROJECT TEAM &amp; ACKNOWLEDGEMENTS</div><div class="studio-team-grid">'+''.join(cards)+'</div></div>',unsafe_allow_html=True)



def workflow_animation():
    st.subheader('Single-cell analysis journey')
    motion=st.toggle('Animate workflow',value=True,key='studio_v6_animate')
    p=ASSETS/('workflow.gif' if motion else 'workflow_poster.png')
    if p.is_file():
        mime='image/gif' if motion else 'image/png'
        data=base64.b64encode(p.read_bytes()).decode('ascii')
        st.markdown(f'<img src="data:{mime};base64,{data}" alt="Single cells to sequencing, QC and alignment, count matrix, Scanpy, then expression, regulation and pathways" style="width:100%;height:auto;border:1px solid #dce7ed;border-radius:12px">',unsafe_allow_html=True)
    st.caption('Illustration only, not live experiment data. Expression, regulation and pathways are downstream branches; eligibility depends on the input and study design.')


PURPOSE = {
 'Dashboard':'Monitor one experiment from input validation to biological interpretation. The overview summarizes the recorded workflow status and cell-analysis outcomes.',
 'Input':'Select the appropriate input, confirm assay and biological metadata, and define reproducible settings before starting an isolated experiment.',
 'Upstream':'Evaluate sequencing quality and convert compatible raw paired reads into a gene-by-cell UMI count matrix with a documented genome reference.',
 'Scanpy':'Retain suitable cells and informative genes, normalize expression, build a low-dimensional representation, discover clusters and identify their characteristic markers.',
 'DE':'Quantify expression differences between genuine biological conditions using sample-level or paired comparisons; distinguish effect size from statistical evidence.',
 'GRN':'Infer candidate transcription-factor target relationships, refine them with motif evidence and estimate regulon activity within cells.',
 'Pathways':'Relate gene expression and eligible differential-expression results to documented biological gene sets, using enrichment and descriptive activity scoring.',
 'Reports':'Collect run-specific figures, tables, configuration, quality decisions and limitations for reproducible review, sharing and further analysis.'
}

THEORY = {
 'Dashboard': [
 ('What is single-cell RNA sequencing?', 'It measures RNA molecules in individual captured cells, revealing expression heterogeneity hidden by bulk averages. The studio accepts compatible raw reads or previously quantified raw counts.'),
 ('How the workflow fits together', 'FastQC assesses reads; MultiQC aggregates QC; Cell Ranger aligns and quantifies; Scanpy filters, normalizes and clusters; eligible DE, regulatory inference and pathway analysis interpret the processed expression data.'),
 ('How to read the overview', 'Input cells are detected/loaded cells; retained cells and genes are those kept after filters. Clusters are computational groups, not automatically confirmed cell types. Select the exact experiment using the sidebar.'),
 ('Status and significance', 'PASS means configured checks were met; WARNING means a result needs qualified interpretation; FAIL means a stage did not meet its requirements; SKIPPED means the stage was not executed or was inapplicable. A terminal progress bar counts resolved stages, not successful analyses. No status alone proves biological validity.')],
 'Input': [
 ('Choose the input', 'Demo uses synthetic counts for practice only. FASTQ performs read QC and quantification before downstream analysis. Count matrix starts from raw counts; choose CSV/TSV, H5AD, Cell Ranger H5 or MEX as appropriate.'),
 ('FASTQ folder and library', 'Choose the extracted directory containing matching R1 and R2 reads for one sample prefix; multiple sequencing lanes of that library can be included. Barcode/UMI reads and RNA reads have different roles. Select the actual library chemistry from the preparation information; the backend auto-detects it during alignment.'),
 ('Genome reference', 'Select the extracted human Cell Ranger reference directory, not its archive. It must contain reference.json, genome FASTA, gene annotation and STAR index files. The reference determines the genome build and gene annotation used for quantification.'),
 ('Count matrix formats', 'CSV/TSV expects cell IDs and raw nonnegative integer counts, with cells as rows unless the supported metadata-assisted orientation detection applies. H5AD must contain a raw counts layer (or X only if raw). H5 is a compatible gene-expression matrix; MEX is the directory containing matrix.mtx, features/genes and barcodes (gzip variants allowed). Never input normalized expression as raw counts.'),
 ('Metadata and biological design', 'cell_id must match matrix IDs; sample_id identifies an independent sample and condition gives the biological group. Paired designs also need donor_id. Sequencing lanes or many cells from one donor are not biological replicates. Confirm the reference and treatment labels exactly.'),
 ('Resource and filter settings', 'CPU threads and RAM must fit the authorized allocation. Free disk must satisfy the active storage policy. Min genes and UMIs filter low-depth cells; mitochondrial percentage flags potential stress; HVG count controls informative features. Example PBMC starting values are 200 genes, 500 UMIs, 20% mitochondrial fraction and 2,000 HVGs; adapt to the dataset. Selecting actual pySCENIC requests the real network analysis.'),
 ('Starting and interpreting validation', 'Use an authorized local folder or enter its path. Review the sample prefix, reference, settings and validation messages before Start analysis. A disabled button requires resolving its underlying input/resource problem. The run ID identifies the saved experiment; editing settings only affects the next run.')],
 'Upstream': [
 ('FastQC: sequencing-quality assessment', 'FASTQ stores read bases and quality scores. Per-base quality indicates reliability; Q30 corresponds to about one error per 1,000 base calls. GC distributions, sequence content, adapters and duplication reveal potential issues.'),
 ('MultiQC: consolidated report', 'MultiQC aggregates QC across files and lanes so unusual samples can be identified. Check that each expected paired read is represented; inspect each warning in its original report.'),
 ('Assay-aware interpretation', 'Barcode/UMI read composition is structured by design. RNA abundance and PCR amplification can increase duplication; a FastQC warning is not automatically a failed single-cell assay. Do not indiscriminately trim barcode reads or deduplicate FASTQs. Review Cell Ranger metrics and the library protocol.'),
 ('Cell Ranger: alignment and quantification', 'Reads are associated with barcodes and UMIs and assigned to genes against a reference. UMI-aware processing estimates captured molecules and cell calling generates a filtered expression matrix. The current wrapper does not generate BAM files.'),
 ('Read the alignment metrics', 'Estimated cells measures cell calls; reads per cell reflects depth; median genes per cell reflects detection; valid barcode/UMI percentages indicate compatible reads; Q30 measures base quality; mapping metrics describe alignment; saturation estimates the extent of repeated sampling of detected molecules. High saturation does not alone prove a good sample.'),
 ('Outputs and criteria', 'Review FastQC HTML, MultiQC HTML, Cell Ranger metrics/web summary and filtered count matrix. Check reference and pairing, output status, and warnings. Matrix-only input does not repeat sequencing QC or alignment. Cell-level thresholds are applied in Scanpy, not FastQC.')],
 'Scanpy': [
 ('Cell and gene quality control', 'Detected genes = nonzero genes per cell; total UMIs = captured molecules estimated per cell; mitochondrial UMI % can signal stress or tissue biology. Min/max genes, min UMIs, min cells per gene and max mitochondrial % control filtering. Inspect violin plots and counts-versus-genes scatter; dashed lines indicate configured thresholds.'),
 ('Normalization, log1p and HVGs', 'Normalize for differences in sequencing depth and compress the expression scale with log1p. Highly variable genes highlight informative cell-to-cell differences; they are not necessarily statistically differentially expressed. Raw counts are retained separately for count-aware analyses.'),
 ('PCA, nearest neighbours and UMAP', 'PCA compresses informative expression patterns. A neighbour graph links similar cells; smaller neighbourhoods emphasize local structure. UMAP visualizes the graph in two dimensions. UMAP axes have no physical units and global distances are not exact biological distances.'),
 ('Leiden clustering and marker genes', 'Resolution controls cluster granularity; larger values often yield more groups. Marker ranking identifies genes that characterize groups. The marker heatmap shows mean log-normalized expression by cluster. Review marker coherence and cluster sizes before assigning cell identities.'),
 ('How to interpret and export', 'Check retained cells/genes, valid embeddings, HVG plot, UMAP and marker tables. Download AnnData and plots for reuse. The dense limit is 50 million entries in this build; automatic cell-type annotation, doublet correction and ambient RNA correction are not implemented.')],
 'DE': [
 ('Biological question and design', 'Condition-level DE asks which genes differ across conditions at the biological-sample level. Independent samples or matched donors are required; one donor with many cells is not a replicated comparison. The current single-sample FASTQ path skips this stage.'),
 ('Pseudobulk and tests', 'Aggregate raw UMI counts by sample, then compare normalized expression across biological units. This build uses exploratory log2-CPM Welch/paired tests; it is not batch-adjusted. Within-cluster comparison requires sufficient genuine replicates.'),
 ('FDR and fold change', 'Log2FC +1 means approximately twofold higher in treatment, -1 approximately half, subject to the method. Absolute log2FC sets a minimum effect. FDR-adjusted p-values account for multiple testing under the method assumptions; 0.05 is a common cutoff, not proof of a biological mechanism.'),
 ('How to read results', 'Volcano x-axis represents signed effect size; y-axis is minus log10 adjusted p-value. Inspect direction, effect, FDR and sample design together. Marker genes from Scanpy can describe within-sample clusters; they do not substitute for replicated condition DE.')],
 'GRN': [
 ('Regulatory networks and regulons', 'Transcription factors influence expression; inferred target sets are called regulons. GRNBoost2 estimates associations, cisTarget prunes candidates using motif rankings and AUCell scores target enrichment per cell. Inferred links are hypotheses, not causal proof.'),
 ('Required input and criteria', 'Use processed human expression, compatible human TF list, motif annotations, ranking database and the separate pySCENIC environment. Enable actual pySCENIC for a real run. Worker count controls parallelism, AUC threshold controls the ranking fraction, motif NES threshold controls evidence strength.'),
 ('How to read results', 'TF-target adjacency weights reflect inferred association, not binding probability. Regulon membership lists inferred targets. AUCell activity heatmap compares enrichment patterns across cells/clusters; inspect the color scale and regulon identities.'),
 ('Limitations and skip reasons', 'If real GRN is not requested, this stage is skipped. Synthetic demo scores are not motif-pruned real pySCENIC. No inferred network proves regulatory direction experimentally; review reference coverage and validate important links.')],
 'Pathways': [
 ('Pathway library', 'A GMT file records gene-set name, description and member gene symbols. Use a versioned human gene-set library with matching identifiers; the six built-in demonstration sets are not comprehensive.'),
 ('ORA: over-representation', 'ORA asks whether significant genes occur in a pathway more often than expected among eligible tested genes. This build requires valid condition DE. Interpret adjusted p-values, overlap and tested background; an empty significant list is not automatically an error.'),
 ('GSEA: ranked enrichment', 'GSEA uses a signed ranking to assess whether pathway genes concentrate at its top or bottom. NES is the normalized enrichment score; its sign shows ranking direction. Permutations control numerical resolution, and FDR accounts for multiple testing. A reported zero permutation estimate is not exact zero.'),
 ('Decoupler: activity scoring', 'Z-score or ULM scoring summarizes gene-set-associated expression activity. Inspect the activity heatmap, its legend and the gene-set table. Scores from different methods need not share a scale, and descriptive per-cell scores are not donor-level significance.'),
 ('Settings and interpretation', 'Minimum/maximum matched genes control eligible set size; FDR sets the enrichment cutoff; more GSEA permutations increase resolution and cost. With one sample the current pipeline computes descriptive activity only; condition ORA/GSEA need eligible DE. Neither enrichment nor activity alone proves pathway activation.')],
 'Reports': [
 ('What to retain', 'Keep the selected run ID, input provenance, reference version, parameters, status.json, reports, tables and plots. The processed AnnData remains on the workstation. Review technical logs when a stage fails.'),
 ('Reading a report', 'Check input design, QC, each recorded status and limitations before drawing conclusions. PASS does not validate a biological hypothesis, WARNING needs review, FAIL and SKIPPED must not be represented as completed scientific analyses.'),
 ('Export and reproducibility', 'Download module or combined HTML reports, plots and CSV tables. Browser Print / Save as PDF makes a printable copy. Preserve the configuration and exact software/reference versions. Settings changes create a fresh run rather than altering the existing results.'),
 ('Research integrity', 'Report real and synthetic experiments separately. Do not claim condition-level effects without biological replicates or publish private data without permission. This research prototype is not a validated clinical diagnostic or secure public multi-user platform.')]
}


def purpose(stage):
    st.markdown('**Purpose**')
    st.write(PURPOSE[stage])


def theory(stage):
    st.divider()
    with st.expander('Theory',expanded=False):
        for title, text in THEORY[stage]:
            st.markdown('**'+title+'**')
            st.write(text)
        st.caption('Interpret all results in the context of the experimental design and biological evidence.')


REPORT_CREDIT_HTML = '''<div style="border-bottom:1px solid #dce7ef;padding-bottom:12px;margin-bottom:20px"><strong>BIOINFORMATICS LAB</strong><br>Department of Biotechnology, MNNIT Allahabad,Prayagraj, INDIA<br><small>Faculty Supervisor: Dr. ASHUTOSH MANI (Associate Professor) · Research guidance: Ashish Kumar (PhD scholar) · Project developer: Himanshu Kumar</small></div>'''
