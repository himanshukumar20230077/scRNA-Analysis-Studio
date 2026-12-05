"""Bounded public demonstration. No uploads, filesystem browser or job execution."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, fisher_exact, spearmanr
import streamlit as st

GENES = ['CD3D','CD3E','TRAC','IL7R','MS4A1','CD79A','CD74','HLA-DRA','LYZ','S100A8','S100A9','FCGR3A','STAT1','IRF7','ISG15','IFIT1','MX1','OAS1','NFKB1','JUN','FOS','ACTB','GAPDH','MT-CO1','MT-ND1','RPLP0']
SETS = {'T-cell markers': GENES[:4], 'B-cell markers': GENES[4:8], 'Myeloid markers': GENES[8:12], 'Interferon response (illustrative)': GENES[12:18], 'Immediate response (illustrative)': GENES[18:21]}

def bh(p):
    p=np.asarray(p,float); order=np.argsort(p); n=len(p)
    q=np.empty(n); q[order]=np.minimum(1,np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1]); return q

def analyze(seed, min_counts, max_mt):
    rng=np.random.default_rng(seed); n=180
    sample=np.repeat(np.arange(6),30); condition=np.where(sample<3,'Control','Stimulated'); celltype=np.tile(np.repeat(['T-like','B-like','Myeloid-like'],10),6)
    rate=np.full((n,len(GENES)),2.0)
    for i,t in enumerate(['T-like','B-like','Myeloid-like']): rate[celltype==t,i*4:i*4+4]*=5
    rate[sample>=3,12:18]*=4
    rate*=rng.lognormal(0,.16,(6,len(GENES)))[sample]
    counts=rng.poisson(rate); counts[::17,23:25]*=9; counts[1::19]//=3
    total=counts.sum(1); mt=100*counts[:,23:25].sum(1)/np.maximum(total,1); detected=(counts>0).sum(1)
    keep=(total>=min_counts)&(mt<=max_mt)&(total>0)
    qc=pd.DataFrame({'UMI counts':total,'Detected genes':detected,'Mitochondrial %':mt,'Retained':keep,'Sample':sample+1,'Condition':condition})
    raw=counts[keep]; s=sample[keep]; ct=celltype[keep]; co=condition[keep]
    if len(raw)<4: return {'qc':qc,'error':'Too few cells retained. Relax QC filters.'}
    log=np.log1p(raw*10000/raw.sum(1,keepdims=True)); scaled=(log-log.mean(0))/np.maximum(log.std(0),1e-8)
    u,sv,_=np.linalg.svd(scaled,full_matrices=False); pc=u[:,:2]*sv[:2]
    embedding=pd.DataFrame({'PC1':pc[:,0],'PC2':pc[:,1],'Simulated cell identity':ct,'Condition':co})
    means=pd.DataFrame(log,columns=GENES).groupby(ct).mean()
    pb=np.array([raw[s==i].sum(0) for i in range(6)]); valid=pb.sum(1)>0
    de=None; ora=None
    if valid[:3].sum()>=2 and valid[3:].sum()>=2:
        cpm=np.log2(1+pb[valid]*1e6/pb[valid].sum(1,keepdims=True)); ids=np.arange(6)[valid]
        a,b=cpm[ids<3],cpm[ids>=3]; stat,p=ttest_ind(b,a,axis=0,equal_var=False); finite=np.isfinite(p)&np.isfinite(stat)
        de=pd.DataFrame({'Gene':np.array(GENES)[finite],'Difference in mean log2(CPM+1)':(b.mean(0)-a.mean(0))[finite],'Welch t':stat[finite],'p-value':p[finite]}); de['FDR']=bh(de['p-value']); de=de.sort_values('FDR')
        bg=set(de.Gene); rows=[]
        for direction,sign in [('Up',1),('Down',-1)]:
            query=set(de.loc[(de.FDR<=.1)&(de['Difference in mean log2(CPM+1)']*sign>0),'Gene'])
            if not query: continue
            for name,genes in SETS.items():
                g=set(genes)&bg; a=len(query&g); b=len(query-g); c=len(g-query); d=len(bg-(query|g))
                rows.append((direction,name,a,len(query),fisher_exact([[a,b],[c,d]],alternative='greater').pvalue))
        ora=pd.DataFrame(rows,columns=['Direction','Illustrative gene set','Overlap','Query size','p-value'])
        if len(ora): ora['FDR']=bh(ora['p-value']); ora=ora.sort_values('FDR')
    activity=pd.DataFrame({name:log[:,[GENES.index(g) for g in genes]].mean(1) for name,genes in SETS.items()}).groupby(ct).mean()
    corr=[]
    for tf in ['STAT1','IRF7','NFKB1','JUN']:
        for gene in GENES:
            if gene==tf: continue
            x,y=log[:,GENES.index(tf)],log[:,GENES.index(gene)]
            if np.std(x)>0 and np.std(y)>0: corr.append((tf,gene,spearmanr(x,y).statistic))
    grn=pd.DataFrame(corr,columns=['Candidate TF','Gene','Spearman rho']); grn=grn.sort_values('Spearman rho',key=abs,ascending=False)
    return dict(qc=qc,embedding=embedding,means=means,de=de,ora=ora,activity=activity,grn=grn,raw=pd.DataFrame(raw,columns=GENES),valid_samples=int(valid.sum()))

def download(df,name):
    st.download_button('Download '+name,df.to_csv(index=True).encode(),name+'.csv','text/csv',key='dl_'+name)

def main():
    st.set_page_config(page_title='Automated Single Cell Analysis Studio',page_icon='🧬',layout='wide')
    # Use Streamlit's native theme for all colors, including dark mode.
    # Never force a light background while retaining dark-theme text.
    st.markdown("""<style>
    .block-container {max-width: 1380px; padding-top: 2.2rem; padding-bottom: 2rem;}
    [data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p {line-height: 1.45;}
    </style>""",unsafe_allow_html=True)
    assets=Path(__file__).resolve().parents[1]/'app'/'studio_assets'
    with st.sidebar:
        logo,brand=st.columns([1,3],vertical_alignment='center')
        if (assets/'mnnit_logo.png').is_file(): logo.image(str(assets/'mnnit_logo.png'),width=76)
        brand.markdown('**BIOINFORMATICS LAB**')
        st.caption('Department of Biotechnology, MNNIT Allahabad, Prayagraj, INDIA')
        st.divider()
        st.caption('NAVIGATION')
        page=st.radio('Explore',['Dashboard','Input & QC','Downstream Analysis','Differential Expression','Regulatory Networks','Pathway Analysis','Reports'],label_visibility='collapsed')
        st.divider()
        with st.expander('PROJECT TEAM',expanded=True):
            st.markdown('Faculty Supervisor  \n**Dr. ASHUTOSH MANI**  \n(Associate Professor)')
            st.markdown('Research guidance · PhD scholar  \n**Ashish Kumar**')
            st.markdown('Project developer  \n**Himanshu Kumar**')
    st.title('Automated Single Cell Analysis Studio')
    st.caption('BIOINFORMATICS LAB  /  PUBLIC CLOUD DEMONSTRATION')
    with st.expander('About this edition',expanded=False):
        st.write('This independent public demonstration runs a small synthetic dataset in the cloud. It has no connection to the lab workstation or private research files. The full workstation pipeline executes FastQC, Cell Ranger, Scanpy, UMAP, Leiden, pySCENIC, GSEApy and Decoupler; these tools are not executed by this demo.')
    st.caption('Interactive educational analysis · All live results use simulated data.')
    with st.sidebar.form('settings'):
        st.subheader('Configure Analysis'); seed=st.number_input('Synthetic random seed',0,9999,42); low=st.slider('Minimum UMI counts',0,150,30,5); high=st.slider('Maximum mitochondrial %',5,100,25,5); apply=st.form_submit_button('Apply to demo')
    if apply or 'demo_params' not in st.session_state: st.session_state.demo_params=(int(seed),int(low),int(high))
    params=st.session_state.demo_params
    result=st.cache_data(max_entries=8,show_spinner=False)(analyze)(*params)
    qc=result['qc']; retained=int(qc.Retained.sum())
    with st.expander('Analysis Parameters Used'):
        st.table(pd.DataFrame({'Parameter':['Seed','Minimum UMI counts','Maximum mitochondrial %'],'Value':params,'Purpose':['Deterministic simulation','Remove low-count cells','Filter high mitochondrial fraction']}))
    if page=='Dashboard':
        st.subheader('Experiment overview')
        a,b,c,d=st.columns(4)
        for col,label,value in [(a,'Simulated cells',len(qc)),(b,'Retained cells',retained),(c,'Genes',len(GENES)),(d,'Simulated samples',6)]:
            with col:
                with st.container(border=True): st.metric(label,value)
        st.progress(retained/len(qc),text=f'QC retention: {retained}/{len(qc)} cells ({retained/len(qc):.1%})')
        st.subheader('Analysis workflow')
        with st.container(border=True):
            st.markdown('**Live cloud workflow**')
            st.markdown('Synthetic counts → QC → Normalization → PCA → Pseudobulk DE → Exploratory correlations & gene-set summaries')
            with st.expander('Full workstation workflow animation',expanded=True):
                st.caption('Overview of the complete laboratory pipeline; not all illustrated stages run in the cloud.')
                if (assets/'workflow.gif').is_file(): st.image(str(assets/'workflow.gif'))
        st.subheader('Recorded workstation benchmark')
        st.caption('Historical public PBMC dataset run; not generated by this cloud demo.')
        a,b,c=st.columns(3)
        a.metric('Estimated cells','1,222'); b.metric('Retained cells','1,171'); c.metric('Leiden clusters','14')
        st.table(pd.DataFrame({'Metric':['Sequencing reads','Regression tests'],'Recorded result':['66,601,887','63 passed']}))
        st.markdown('[View project source and methodology](https://github.com/himanshukumar20230077/scRNA-Analysis-Studio)')
    elif page=='Input & QC':
        st.subheader('Synthetic data and quality control'); st.write('Purpose: explore how filtering changes the retained cell population. Six simulated samples, three per condition; no real FASTQ input.')
        st.scatter_chart(qc,x='UMI counts',y='Mitochondrial %',color='Retained'); st.dataframe(qc,hide_index=True,use_container_width=True); download(qc,'qc_metrics')
    elif 'error' in result:
        st.warning(result['error'])
    elif page=='Downstream Analysis':
        st.subheader('Downstream Analysis'); st.write('Purpose: inspect normalized expression and PCA. Colors are known simulated identities, not inferred cell types or clusters.')
        st.scatter_chart(result['embedding'],x='PC1',y='PC2',color='Simulated cell identity'); st.dataframe(result['means']); download(result['embedding'],'pca_coordinates')
    elif page=='Differential Expression':
        st.subheader('Differential Expression'); st.write('Purpose: compare simulated samples using raw-count pseudobulk aggregation, log2(CPM+1), Welch tests and BH FDR. Not a clinical or biological validation.')
        if result['de'] is None: st.warning('Insufficient retained biological sample groups for comparison.')
        else: st.dataframe(result['de'],hide_index=True,use_container_width=True); st.bar_chart(result['de'].set_index('Gene')['Difference in mean log2(CPM+1)']); download(result['de'],'pseudobulk_demo')
    elif page=='Regulatory Networks':
        st.subheader('Exploratory TF–gene co-expression'); st.warning('Spearman correlations only; not pySCENIC, regulon inference or causal evidence.'); st.dataframe(result['grn']); download(result['grn'],'coexpression_demo')
    elif page=='Pathway Analysis':
        st.subheader('Illustrative gene-set analysis'); st.write('Directional Fisher ORA uses finite tested genes as background and FDR ≤ 0.10 to select queries. Tiny teaching sets, not a comprehensive pathway library.')
        if result['ora'] is None or result['ora'].empty: st.info('No eligible significant gene query; ORA is not available.')
        else: st.dataframe(result['ora']); download(result['ora'],'ora_demo')
        st.subheader('Mean log-normalized gene-set expression'); st.caption('Descriptive scores, not Decoupler or evidence of causal pathway activation.'); st.bar_chart(result['activity']); download(result['activity'],'gene_set_expression')
    elif page=='Reports':
        st.subheader('Download reproducible demo outputs'); download(qc,'qc_report'); download(result['raw'],'retained_synthetic_counts'); download(result['embedding'],'pca_report'); st.download_button('Export parameters',json.dumps(dict(seed=params[0],min_counts=params[1],max_mt_percent=params[2],dataset='synthetic'),indent=2),'demo_parameters.json','application/json')
    with st.expander('Theory & interpretation'):
        st.write('QC thresholds affect retention. PCA summarizes variance after library-size normalization and log transformation. Sample-level tests avoid treating cells as independent biological replicates. Correlation is not causation; gene-set enrichment depends on the tested background and the selected library. All displayed live computations use simulated data.')

if __name__=='__main__': main()
