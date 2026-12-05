"""Whitelisted UI settings for isolated lab runs; never overwrite project defaults."""
import math
from pathlib import Path

# key: (min, max, integer)
LIMITS = {
 'Preprocessing': {'min_genes_per_cell':(1,8000,True),'max_genes_per_cell':(1,100000,True),'min_counts_per_cell':(1,1000000,True),'min_cells_per_gene':(1,10000,True),'max_pct_counts_mt':(0,100,False)},
 'Scanpy': {'n_top_genes':(3,10000,True),'n_pcs':(2,100,True),'n_neighbors':(2,100,True),'clustering_resolution':(.05,3,False),'top_n_markers_per_cluster':(1,50,True)},
 'DE': {'fdr_threshold':(.001,.25,False),'log2fc_threshold':(.01,10,False)},
 'GRN': {'num_workers':(1,8,True),'auc_threshold':(.001,.1,False),'nes_threshold':(3,10,False)},
 'Pathways': {'permutation_num':(100,10000,True),'min_pathway_size':(3,1000,True),'max_pathway_size':(3,5000,True),'fdr_threshold':(.001,.25,False)},
}
SECTIONS={'Preprocessing':'gateway_2_scanpy_qc','Scanpy':'scanpy_analysis','DE':'differential_expression','GRN':'grn_pyscenic','Pathways':'pathway_analysis'}
EXTRA={'DE':{'enable_population_de'},'GRN':{'external_requested'},'Pathways':{'activity_method','gene_set_library','gene_set_path','gene_set_version'}}

def apply_options(cfg,th,req):
    options=req.get('module_options',{})
    if not isinstance(options,dict) or set(options)-set(LIMITS):raise ValueError('Unknown module settings.')
    for stage,vals in options.items():
        if not isinstance(vals,dict) or set(vals)-set(LIMITS[stage])-EXTRA.get(stage,set()):raise ValueError('Unknown option in '+stage)
        dest=(th if stage=='Preprocessing' else cfg)[SECTIONS[stage]]
        for k,v in vals.items():
            if k not in LIMITS[stage]:continue
            lo,hi,integer=LIMITS[stage][k]
            if isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) or not lo<=v<=hi or (integer and v!=int(v)):raise ValueError('Invalid setting: '+k)
            dest[k]=int(v) if integer else float(v)
        if stage=='DE' and 'enable_population_de' in vals:
            if type(vals['enable_population_de']) is not bool:raise ValueError('Invalid population DE setting')
            dest['enable_population_de']=vals['enable_population_de']
        if stage=='GRN' and 'external_requested' in vals:
            if type(vals['external_requested']) is not bool:raise ValueError('Invalid external GRN setting')
            if req['mode']=='Demo' and vals['external_requested']:raise ValueError('Demo GRN remains a labelled approximation.')
            req['grn']=vals['external_requested']
        if stage=='Pathways':
            method=vals.get('activity_method',dest.get('activity_method','zscore'))
            if method not in ('zscore','ulm'):raise ValueError('Invalid activity method')
            dest['activity_method']=method
            lib=vals.get('gene_set_library',dest.get('gene_set_library','builtin_immune_hallmark'))
            if lib not in ('local_gmt','builtin_immune_hallmark'):raise ValueError('Invalid gene-set library')
            dest['gene_set_library']=lib
            if lib=='local_gmt':
                p=Path(vals.get('gene_set_path',dest.get('gene_set_path',''))).expanduser()
                ver=str(vals.get('gene_set_version',dest.get('gene_set_version',''))).strip()
                if not p.is_file() or p.suffix.lower()!='.gmt' or not ver:raise ValueError('Select an existing human GMT and provide its release/version.')
                dest.update(gene_set_path=str(p.resolve()),gene_set_version=ver,gene_set_species='Homo sapiens')
    q=th['gateway_2_scanpy_qc'];sc=cfg['scanpy_analysis'];d=cfg['differential_expression'];p=cfg['pathway_analysis'];g=cfg['grn_pyscenic']
    if q['min_genes_per_cell']>q['max_genes_per_cell']:raise ValueError('Minimum genes cannot exceed maximum genes.')
    if p['min_pathway_size']>p['max_pathway_size']:raise ValueError('Minimum pathway size cannot exceed maximum.')
    # The supplied human ranking DB has 27,090 genes. Retain existing rank limit.
    if g['auc_threshold']>g.get('rank_threshold',5000)/27090:raise ValueError('cisTarget AUC threshold exceeds rank limit.')
    th['gateway_3_differential_expression'].update(fdr_significance_cutoff=d['fdr_threshold'],abs_log2fc_cutoff=d['log2fc_threshold'])
    th['gateway_5_pathway'].update(min_pathway_size=p['min_pathway_size'],max_pathway_size=p['max_pathway_size'],fdr_cutoff=p['fdr_threshold'])
    return cfg,th
