"""Reuse an existing verified Cell Ranger matrix with the native reader.
No raw reads are processed and no source-run files are changed.
"""
from pathlib import Path
import json
import yaml
import pandas as pd
from pipeline.cellranger import read_cellranger_input
from pipeline.lab_inputs import MAX_ENTRIES


def prepare_reused_cellranger(req, run, runs_root):
    root=Path(runs_root).resolve()
    run=Path(run).resolve()
    if run.parent!=root:raise ValueError('Invalid destination run.')
    source_id=req.get('alignment_source_run_id')
    if not isinstance(source_id,str) or not source_id or Path(source_id).name!=source_id:
        raise ValueError('Invalid alignment source run ID.')
    parent=(root/source_id).resolve()
    if parent.parent!=root or parent==run:raise ValueError('Invalid alignment source.')
    saved=json.loads((parent/'request.json').read_text())
    status=json.loads((parent/'status.json').read_text())
    up=json.loads((parent/'upstream.json').read_text())
    cfg=yaml.safe_load((parent/'config.yaml').read_text())
    if saved.get('mode')!='FASTQ' or status.get('state') not in ('COMPLETED','COMPLETED WITH NOTES','PARTIAL / FAILED') or status.get('stages',{}).get('Upstream',{}).get('status') not in ('PASS','WARNING') or up.get('cellranger_status')!='COMPLETED':
        raise ValueError('Source must be a finished FASTQ run with validated alignment.')
    matrix=Path(up['cellranger_matrix_dir']).resolve()
    if not matrix.is_relative_to((parent/'processed').resolve()) or matrix!=Path(req['input']).resolve() or matrix!=Path(req['reused_cellranger_matrix']).resolve():
        raise ValueError('Requested matrix does not match the verified source run.')
    if req.get('compare') or req.get('sample')!=saved.get('sample') or req.get('condition')!=saved.get('condition'):
        raise ValueError('Single-sample reanalysis must preserve the original sample and condition.')
    counts,features,metadata=read_cellranger_input(cfg,up)
    if counts.shape[0]*counts.shape[1]>MAX_ENTRIES:raise ValueError('Matrix exceeds current dense processing limit.')
    dest=run/'processed';dest.mkdir(exist_ok=True)
    cp=dest/'counts.csv';mp=dest/'metadata.csv'
    pd.DataFrame(counts.toarray(),index=metadata.index,columns=features.index).astype('int64').to_csv(cp,index_label='cell_id')
    metadata.to_csv(mp,index_label='cell_id')
    return cp,mp
