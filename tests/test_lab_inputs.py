import gzip
import pandas as pd
import pytest
from pipeline.lab_inputs import stage_fastqs,fastq_pairs,prepare_matrix

RECORD=b'@read\nACGT\n+\nIIII\n'
def test_mixed_fastq_extensions(tmp_path):
    src=tmp_path/'input';src.mkdir(); (src/'PBMC_S1_L001_R1_001.fq').write_bytes(RECORD)
    with gzip.open(src/'PBMC_S1_L001_R2_001.fq.gz','wb') as f:f.write(RECORD)
    stage=stage_fastqs(src,'PBMC',tmp_path/'staged')
    assert len(list(stage.iterdir()))==2
    for p in stage.iterdir():
        assert p.name.endswith('.fastq.gz')
        with gzip.open(p,'rb') as f:assert f.read()==RECORD
    assert len(list(src.iterdir()))==2

def test_missing_mate(tmp_path):
    (tmp_path/'S_S1_R1_001.fastq').write_bytes(RECORD)
    with pytest.raises(ValueError,match='Missing mate'):fastq_pairs(tmp_path,'S')

def test_tsv_raw_counts_and_metadata(tmp_path):
    p=tmp_path/'counts.tsv';p.write_text('gene\t001\t002\nG1\t5\t2\nG2\t1\t3\n')
    m=tmp_path/'meta.tsv';m.write_text('cell_id\tsample_id\tcondition\n001\tS1\tA\n002\tS2\tB\n')
    a,b=prepare_matrix(p,m,'counts','S','A',tmp_path/'output')
    c=pd.read_csv(a,index_col=0,dtype={0:str});assert list(c.index)==['001','002'];assert c.loc['001','G1']==5
    assert pd.read_csv(b,dtype=str).cell_id.tolist()==['001','002']

def test_invalid_fractional_counts(tmp_path):
    p=tmp_path/'counts.csv';p.write_text('cell,G1,G2\nC1,0.5,2\n')
    with pytest.raises(ValueError,match='integer UMI'):prepare_matrix(p,'','counts','S','A',tmp_path/'out')

def test_duplicate_gene_columns(tmp_path):
    p=tmp_path/'counts.csv';p.write_text('cell,G1,G1\nC1,1,2\n')
    with pytest.raises(ValueError,match='duplicate'):prepare_matrix(p,'','counts','S','A',tmp_path/'out')
