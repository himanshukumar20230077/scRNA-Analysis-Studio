"""Presentation workflow input adapters. No modification of original input files."""
import csv
import gzip
import re
import shutil
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse

FASTQ = re.compile(r'(?P<sample>[A-Za-z0-9_-]+)_S\d+(?:_L\d{3})?_R[12]_\d{3}\.(?:fastq|fq)(?:\.gz)?$')
MAX_ENTRIES = 50_000_000  # Existing downstream pipeline materializes a dense matrix.


def discover_fastqs(directory):
    root = Path(directory).expanduser().resolve()
    if not root.is_dir():
        raise ValueError('Choose an existing FASTQ directory.')
    out = {}
    for p in sorted(root.rglob('*')):
        m = FASTQ.fullmatch(p.name)
        if p.is_file() and m:
            out.setdefault(m['sample'], []).append(p)
    return out


def fastq_pairs(directory, sample):
    selected = discover_fastqs(directory).get(sample, [])
    if not selected:
        raise ValueError('No compatible 10x R1/R2 files found for this sample prefix.')
    names = {}
    for p in selected:
        stem = re.sub(r'\.(?:fastq|fq)(?:\.gz)?$', '', p.name)
        name = stem + '.fastq.gz'
        if name in names:
            raise ValueError('Duplicate FASTQ name across folders: ' + name)
        names[name] = p
        opener = gzip.open if p.name.endswith('.gz') else open
        with opener(p, 'rb') as f:
            h, s, plus, q = [f.readline().rstrip(b'\r\n') for _ in range(4)]
        if not (h.startswith(b'@') and plus.startswith(b'+') and s and len(s)==len(q)):
            raise ValueError('Invalid first FASTQ record: ' + p.name)
    for name in names:
        mate = re.sub(r'_R([12])_(?=\d{3}\.fastq\.gz$)', lambda m: '_R'+('2' if m[1]=='1' else '1')+'_', name)
        if mate not in names:
            raise ValueError('Missing mate: ' + mate)
    return names


def stage_fastqs(directory, sample, dest):
    names = fastq_pairs(directory, sample)
    dest = Path(dest); dest.mkdir(parents=True, exist_ok=False)
    for name, source in names.items():
        if source.name.endswith('.gz'):
            (dest/name).symlink_to(source.resolve())
        else:
            with source.open('rb') as src, gzip.open(dest/name, 'wb', compresslevel=1) as dst:
                shutil.copyfileobj(src,dst)
    return dest


def read_table(path, index_col=None):
    p = Path(path).expanduser().resolve()
    if not p.is_file(): raise ValueError('Missing input file: '+str(p))
    name = p.name.lower().removesuffix('.gz')
    if not name.endswith(('.csv','.tsv','.txt')): raise ValueError('Expected CSV or TSV table.')
    sep='\t' if name.endswith(('.tsv','.txt')) else ','
    opener=gzip.open if p.name.lower().endswith('.gz') else open
    with opener(p,'rt',encoding='utf-8-sig',newline='') as f:
        header=next(csv.reader(f,delimiter=sep),[])
    labels=header[1:] if index_col==0 else header
    if not labels or len(set(labels))!=len(labels) or any(not c.strip() for c in labels):raise ValueError('Missing or duplicate table column labels.')
    return pd.read_csv(p,sep=sep,index_col=index_col,dtype=str,keep_default_na=False)


def read_metadata(path):
    m = read_table(path)
    required = ['cell_id','sample_id','condition']
    if not set(required).issubset(m.columns): raise ValueError('Metadata requires cell_id, sample_id and condition.')
    if any(m[c].str.strip().eq('').any() for c in required) or m.cell_id.duplicated().any():
        raise ValueError('Missing or duplicate metadata identifiers.')
    return m.set_index('cell_id')


def prepare_matrix(input_path, metadata_path, counts_layer, sample, condition, dest):
    p = Path(input_path).expanduser().resolve(); dest = Path(dest)
    if not p.exists(): raise ValueError('Input matrix does not exist.')
    meta = read_metadata(metadata_path) if metadata_path else None
    embedded = None
    if p.is_dir() or p.suffix.lower() in ('.h5ad','.h5'):
        import scanpy as sc
        if p.is_dir():
            a = sc.read_10x_mtx(p, var_names='gene_symbols', make_unique=False, gex_only=True)
        elif p.suffix.lower()=='.h5':
            a = sc.read_10x_h5(p, gex_only=True)
        else:
            a = sc.read_h5ad(p)
            if {'sample_id','condition'}.issubset(a.obs.columns): embedded = a.obs[['sample_id','condition'] + [c for c in ['donor_id','batch'] if c in a.obs]].copy()
        x = a.layers[counts_layer] if p.suffix.lower()=='.h5ad' and counts_layer != 'X' else a.X
        if a.n_obs*a.n_vars > MAX_ENTRIES: raise ValueError('Matrix exceeds presentation build dense-size limit (50 million entries).')
        if not a.obs_names.is_unique or not a.var_names.is_unique: raise ValueError('Duplicate cell or gene labels; provide unique identifiers before analysis.')
        frame = pd.DataFrame(x.toarray() if sparse.issparse(x) else x,index=a.obs_names,columns=a.var_names)
    else:
        frame = read_table(p,index_col=0)
        if meta is not None and set(frame.columns)==set(meta.index) and set(frame.index)!=set(meta.index): frame = frame.T
    frame.index=frame.index.map(str); frame.columns=frame.columns.map(str)
    if frame.size > MAX_ENTRIES: raise ValueError('Matrix exceeds presentation build dense-size limit (50 million entries).')
    if not frame.index.is_unique or not frame.columns.is_unique or any(not x.strip() for x in [*frame.index,*frame.columns]): raise ValueError('Cell and gene IDs must be unique and nonempty.')
    frame=frame.apply(pd.to_numeric,errors='raise'); x=frame.to_numpy(dtype=float)
    if not np.isfinite(x).all() or (x<0).any() or (x!=np.floor(x)).any() or (x>=2**63).any(): raise ValueError('Raw nonnegative integer UMI counts required, not normalized/log expression.')
    if meta is None: meta=embedded
    if meta is None:
        if not sample.strip() or not condition.strip(): raise ValueError('Provide sample ID and condition, or metadata.')
        meta=pd.DataFrame({'sample_id':sample,'condition':condition}, index=frame.index)
    meta.index=meta.index.map(str)
    if not meta.index.is_unique or set(meta.index)!=set(frame.index): raise ValueError('Metadata cell IDs must match count matrix exactly.')
    if any(meta[c].isna().any() or meta[c].astype(str).str.strip().eq('').any() for c in ('sample_id','condition')): raise ValueError('Missing sample or condition labels.')
    if (meta.groupby('sample_id')['condition'].nunique()>1).any(): raise ValueError('Each sample ID must belong to one condition.')
    dest.mkdir(parents=True,exist_ok=True)
    frame.astype(np.int64).to_csv(dest/'counts.csv',index_label='cell_id')
    meta.loc[frame.index].to_csv(dest/'metadata.csv',index_label='cell_id')
    return dest/'counts.csv', dest/'metadata.csv'
