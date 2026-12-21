#!/usr/bin/env python3
"""BARK: Background-Aware Compositional Bias Detection in Protein Sequences

Author: Alexandre G. de Brevern
Affiliation: Université Paris Cité and Université de la Réunion, INSERM,
    EFS, BIGR U1134, DSIMB Bioinformatics team, F-75015 Paris, France
Contact: alexandre.debrevern@u-pariscite.fr
ORCID: https://orcid.org/0000-0001-7112-5626
Project stabilization and testing date: 20 December 2026

Compares Swiss-Prot reviewed with SP30nr, then analyzes the SP30nr
amino-acid background against AAindex1 scales. See README.md for details.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import re
import sys
import warnings
from pathlib import Path

try:
    import numpy as np
    import pandas as pd
    from scipy import stats
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
except ImportError as exc:
    sys.exit(f'Missing dependency: {exc}. Install numpy pandas scipy matplotlib.')

ROOT = Path(__file__).resolve().parent
AA = 'ARNDCQEGHILKMFPSTWYV'
HIST_LABELS = {'A':'Alpha/turn','B':'Beta','C':'Composition','H':'Hydrophobicity','P':'Physicochemical','O':'Other'}


def args_parser():
    p = argparse.ArgumentParser(description=__doc__)
    reference = p.add_mutually_exclusive_group(required=True)
    reference.add_argument('--reviewed-fasta', type=Path, help='Full reviewed Swiss-Prot FASTA (optionally .gz)')
    reference.add_argument('--reviewed-frequencies', type=Path, help='20-AA frequencies from the full reviewed Swiss-Prot set (TSV)')
    sp = p.add_mutually_exclusive_group()
    sp.add_argument('--frequencies', type=Path, default=None, help='SP30nr frequencies TSV (default: bundled file)')
    sp.add_argument('--sp30nr-fasta', type=Path, help='SP30nr FASTA (optionally .gz), used to calculate frequencies and sequence count')
    p.add_argument('--aaindex', type=Path, default=Path('aaindex1'), help='Original AAindex1 flat file')
    p.add_argument('--ontology', type=Path, default=ROOT/'classifications/AAontology_553_analysis.tsv')
    p.add_argument('--historical', type=Path, default=ROOT/'classifications/Tomii_Kanehisa_classification.tsv')
    p.add_argument('--output', type=Path, default=Path('Results'))
    return p.parse_args()


def read_frequency(path):
    tab = pd.read_csv(path, sep='\t', dtype={'aa':str})
    names = {str(c).lower():c for c in tab.columns}
    ac = next((names[x] for x in ('aa','amino_acid','residue') if x in names), None)
    fc = next((names[x] for x in ('normalized_frequency','frequency','freq','probability','p') if x in names), None)
    if ac is None or fc is None:
        raise ValueError(f'{path}: expected amino acid and frequency columns; found {list(tab.columns)}')
    tab = tab.rename(columns={ac:'aa',fc:'frequency'})
    tab['aa'] = tab.aa.astype(str).str.strip().str.upper()
    tab = tab[tab.aa.isin(list(AA))].copy()
    if tab.aa.duplicated().any() or set(tab.aa)!=set(AA):
        raise ValueError('Exactly one row for each of the 20 canonical amino acids is required.')
    tab['frequency']=pd.to_numeric(tab.frequency,errors='raise')
    if not np.isfinite(tab.frequency).all() or (tab.frequency<0).any() or tab.frequency.sum()<=0:
        raise ValueError('Frequencies must be finite, non-negative and have a positive sum.')
    orig_sum=float(tab.frequency.sum())
    tab['frequency'] /= orig_sum
    tab=tab.set_index('aa').loc[list(AA)].reset_index()
    if np.ptp(tab.frequency.to_numpy()) == 0: raise ValueError('Correlation undefined for constant frequencies.')
    return tab,orig_sum



def read_fasta_frequencies(path):
    """Stream a FASTA and count AA20; report all other sequence symbols."""
    opener = gzip.open if path.suffix.lower() == '.gz' else open
    symbols = Counter()
    n_sequences = 0
    empty_sequences = 0
    current_length = None
    with opener(path, 'rt', encoding='utf-8-sig', errors='strict') as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current_length == 0:
                    empty_sequences += 1
                current_length = 0
                n_sequences += 1
            else:
                if current_length is None:
                    raise ValueError(f'{path}:{number}: sequence data before the first FASTA header')
                sequence = ''.join(line.split()).upper()
                symbols.update(sequence)
                current_length += len(sequence)
    if n_sequences == 0:
        raise ValueError(f'{path}: no FASTA records found')
    if current_length == 0:
        empty_sequences += 1
    aa_count = sum(symbols[x] for x in AA)
    if aa_count == 0:
        raise ValueError(f'{path}: no standard amino acids found')
    frequency = pd.DataFrame({'aa':list(AA), 'count':[symbols[x] for x in AA]})
    frequency['frequency'] = frequency['count'] / aa_count
    other = {k:v for k,v in sorted(symbols.items()) if k not in AA}
    metadata = {'source_type':'fasta', 'n_sequences':n_sequences,
                'n_empty_sequences':empty_sequences, 'aa20_residues':aa_count,
                'non_aa20_residues':sum(other.values()), 'non_aa20_symbols':other}
    return frequency, metadata


def frequency_table_metadata(path):
    table, original_sum = read_frequency(path)
    metadata = {'source_type':'frequency_tsv', 'n_sequences':None,
                'aa20_residues':None, 'non_aa20_residues':None,
                'non_aa20_symbols':None, 'original_frequency_sum':original_sum}
    if 'count' in table.columns:
        try:
            counts = pd.to_numeric(table['count'], errors='raise')
            if not np.isfinite(counts).all() or (counts < 0).any():
                raise ValueError('Counts must be finite and non-negative')
            metadata['aa20_residues'] = float(counts.sum())
        except (ValueError,TypeError) as exc:
            raise ValueError(f'{path}: invalid count column: {exc}') from exc
    return table, metadata


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda:handle.read(1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def compare_reference_frequencies(reviewed, sp30nr, out):
    left = reviewed[['aa','frequency']].rename(columns={'frequency':'frequency_reviewed'})
    right = sp30nr[['aa','frequency']].rename(columns={'frequency':'frequency_SP30nr'})
    comparison = left.merge(right, on='aa', validate='one_to_one')
    for frame, name in [(reviewed,'count_reviewed'), (sp30nr,'count_SP30nr')]:
        if 'count' in frame.columns:
            comparison = comparison.merge(frame[['aa','count']].rename(columns={'count':name}), on='aa', validate='one_to_one')
        else:
            comparison[name] = np.nan
    comparison['difference_percentage_points'] = 100*(comparison.frequency_SP30nr-comparison.frequency_reviewed)
    comparison['SP30nr_over_reviewed'] = np.divide(comparison.frequency_SP30nr, comparison.frequency_reviewed, out=np.full(20,np.nan), where=comparison.frequency_reviewed.to_numpy()>0)
    comparison = comparison[['aa','count_reviewed','frequency_reviewed','count_SP30nr','frequency_SP30nr','difference_percentage_points','SP30nr_over_reviewed']]
    comparison.to_csv(out/'00_SwissProt_reviewed_vs_SP30nr_frequencies.tsv',sep='\t',index=False,float_format='%.10g')
    x=comparison.frequency_reviewed.to_numpy(); y=comparison.frequency_SP30nr.to_numpy()
    pr=float(stats.pearsonr(x,y).statistic) if np.ptp(x)>0 and np.ptp(y)>0 else None
    sr=float(stats.spearmanr(x,y).statistic) if np.ptp(x)>0 and np.ptp(y)>0 else None
    m=(x+y)/2
    js=float((stats.entropy(x,m,base=2)+stats.entropy(y,m,base=2))/2)
    metrics={'pearson_r_20_types':pr, 'spearman_rho_20_types':sr,
             'total_variation_distance':float(np.abs(x-y).sum()/2),
             'jensen_shannon_divergence_bits':js,
             'max_absolute_difference_percentage_points':float(np.abs((y-x)*100).max())}
    pd.DataFrame([metrics]).to_csv(out/'00_SwissProt_reviewed_vs_SP30nr_summary.tsv',sep='\t',index=False)
    order=np.arange(len(comparison));fig,axes=plt.subplots(2,1,figsize=(11,7),sharex=True)
    axes[0].bar(order-.2,100*x,width=.4,label='Swiss-Prot reviewed',color='#d9942e')
    axes[0].bar(order+.2,100*y,width=.4,label='SP30nr',color='#2878a4')
    axes[0].set_ylabel('Frequency (%)');axes[0].legend(frameon=False)
    axes[1].bar(order,100*(y-x),color=np.where(y>=x,'#2878a4','#d9942e'))
    axes[1].axhline(0,color='black',linewidth=.6)
    axes[1].set_ylabel('SP30nr − reviewed\n(percentage points)')
    axes[1].set_xticks(order,comparison.aa);axes[1].set_xlabel('Amino acid')
    fig.suptitle('Amino acid frequencies: Swiss-Prot reviewed and SP30nr')
    saveplot(fig,out/'00_SwissProt_reviewed_vs_SP30nr')
    return metrics


def parse_aaindex(path):
    text=path.read_text(encoding='utf-8',errors='replace')
    records=[]
    for block in re.split(r'^//\s*$',text,flags=re.M):
        lines=block.splitlines(); fields={}; last=None; vals=[]; in_values=False
        for line in lines:
            if re.match(r'^I\s',line):
                in_values=True;last=None;continue
            if in_values:
                if re.match(r'^\s*$',line): continue
                if re.match(r'^\s+',line): vals.extend(line.split());continue
                in_values=False
            match=re.match(r'^([HDRATJ])\s+(.*)',line)
            if match:
                last=match.group(1);fields[last]=match.group(2).strip()
            elif last and re.match(r'^\s{2,}\S',line): fields[last]+=' '+line.strip()
            else: last=None
        if 'H' not in fields: continue
        records.append((fields,vals))
    if not records: raise ValueError('No AAindex1 records found. Check the original flat-file format.')
    ids=[x[0]['H'] for x in records]
    if len(set(ids))!=len(ids):raise ValueError('Duplicate AAindex accessions.')
    return records


def bh(p):
    p=np.asarray(p,dtype=float);n=len(p); order=np.argsort(p); ordered=p[order]
    q=np.minimum.accumulate((ordered*n/np.arange(1,n+1))[::-1])[::-1]
    out=np.empty(n);out[order]=np.minimum(q,1);return out


def load_mapping(path, id_columns, rename):
    tab=pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False)
    tab.columns=[str(x).strip() for x in tab.columns]
    idcol=next((x for x in id_columns if x in tab.columns),None)
    if not idcol:raise ValueError(f'{path}: missing identifier, expected one of {id_columns}')
    for k in rename:
        if k not in tab.columns:raise ValueError(f'{path}: missing {k}')
    tab=tab.rename(columns={idcol:'accession',**rename})
    tab['accession']=tab.accession.str.strip().str.upper()
    if (tab.accession=='').any() or tab.accession.duplicated().any():raise ValueError(f'{path}: empty or duplicate identifiers')
    return tab[['accession']+list(rename.values())]


def saveplot(fig,path):
    fig.tight_layout()
    for ext in ('pdf','png'):fig.savefig(str(path)+'.'+ext,dpi=240,bbox_inches='tight')
    plt.close(fig)


def draw_hist(t,out):
    fig,axes=plt.subplots(1,2,figsize=(10,4),sharey=True)
    for ax,col,label,color in zip(axes,['pearson_r','spearman_rho'],['Pearson r','Spearman rho'],['#2878a4','#d99735']):
        ax.hist(t[col],bins=np.linspace(-1,1,21),edgecolor='white',color=color)
        ax.axvline(0,color='black',linestyle='--',linewidth=.8);ax.set(xlim=(-1,1),xlabel=label,ylabel='Number of AAindex1 scales')
    fig.suptitle('SP30nr: distribution across all analyzed scales');saveplot(fig,out/'01_correlations_all')


def draw_categories(t,category,title,out):
    data=t.dropna(subset=[category]); data=data[data[category].astype(str).str.strip()!='']
    if data.empty:return
    cats=list(data.groupby(category,sort=True).size().index); n=len(cats)
    fig,axes=plt.subplots(n,2,figsize=(10,max(3.1,1.35*n)),sharex=True,squeeze=False)
    for i,cat in enumerate(cats):
        g=data[data[category]==cat]
        for j,(col,color) in enumerate([('pearson_r','#2878a4'),('spearman_rho','#d99735')]):
            ax=axes[i,j];ax.hist(g[col],bins=np.linspace(-1,1,21),edgecolor='white',color=color);ax.axvline(0,c='black',ls='--',lw=.65)
            ax.set_xlim(-1,1);ax.set_ylabel('Count')
            if j==0:ax.text(.02,.84,f'{cat}\n(n = {len(g)})',transform=ax.transAxes,fontsize=8,va='top')
            if i==0:ax.set_title(['Pearson r','Spearman rho'][j])
    for ax in axes[-1]:ax.set_xlabel('Correlation coefficient')
    fig.suptitle(title, y=1.002);saveplot(fig,out)


def draw_boxes(t,category,title,out):
    d=t.dropna(subset=[category]);d=d[d[category].astype(str).str.strip()!=''];cats=sorted(d[category].unique())
    if not cats:return
    fig,ax=plt.subplots(figsize=(9,max(3,0.5*len(cats)+1.2)))
    groups=[d.loc[d[category]==c,'pearson_r'].to_numpy() for c in cats]
    ax.boxplot(groups,vert=False,patch_artist=True,showfliers=False,boxprops={'facecolor':'#bad7e5'},medianprops={'color':'#aa4422'})
    rng=np.random.default_rng(42)
    for k,vals in enumerate(groups,1):ax.scatter(vals,k+rng.uniform(-.18,.18,len(vals)),s=7,alpha=.4,color='#285d79')
    ax.set_yticks(range(1,len(cats)+1),[f'{c} (n={len(g)})' for c,g in zip(cats,groups)])
    ax.axvline(0,color='grey',ls='--');ax.set(xlim=(-1,1),xlabel='Pearson r versus SP30nr',title=title);saveplot(fig,out)


def scale_label(accession, description):
    """Use the AAindex identifier and the author-year reference, if present."""
    references = re.findall(r'\([^()]*\b(?:18|19|20)\d{2}[a-z]?\s*\)', str(description), flags=re.I)
    return f"{accession} {references[-1]}" if references else str(accession)


def draw_top(t, values, out):
    top=t.head(20).iloc[::-1]
    fig,ax=plt.subplots(figsize=(11,8))
    colors=np.where(top.pearson_r>=0,'#2878a4','#d36a4a')
    ax.barh(range(len(top)),top.pearson_r,color=colors)
    ax.set_yticks(range(len(top)),[scale_label(r.accession, r.description) for r in top.itertuples()])
    ax.axvline(0,color='black',linewidth=.6)
    ax.set(xlabel='Pearson r versus SP30nr',title='Twenty largest absolute correlations')
    saveplot(fig,out/'04_top20_pearson')
    selected=t.head(6);fig,axes=plt.subplots(2,3,figsize=(11,7),squeeze=False)
    values=pd.DataFrame(values)
    for ax,row in zip(axes.flat,selected.itertuples()):
        g=values[values.accession==row.accession];x=g.frequency.to_numpy();y=g.index_value.to_numpy()
        ax.scatter(x,y,s=15,color='#2878a4')
        for xx,yy,aa in zip(x,y,g.aa):ax.annotate(aa,(xx,yy),xytext=(2,3),textcoords='offset points',fontsize=7)
        coef=np.polyfit(x,y,1);z=np.linspace(x.min(),x.max(),80);ax.plot(z,np.polyval(coef,z),color='grey',lw=.8)
        ax.set_title(f'{scale_label(row.accession, row.description)}\nr={row.pearson_r:.3f}',fontsize=9);ax.set_xlabel('SP30nr frequency');ax.set_ylabel('AAindex1 value')
    for ax in axes.flat[len(selected):]:ax.set_visible(False)
    saveplot(fig,out/'05_top6_scatterplots')


def summarize(t,groups):
    return t.dropna(subset=groups).groupby(groups,dropna=False).agg(n_scales=('accession','size'),pearson_median=('pearson_r','median'),pearson_mean=('pearson_r','mean'),pearson_min=('pearson_r','min'),pearson_max=('pearson_r','max'),spearman_median=('spearman_rho','median'),spearman_min=('spearman_rho','min'),spearman_max=('spearman_rho','max')).reset_index()


def main():
    args=args_parser();out=args.output
    sp_path = args.sp30nr_fasta or args.frequencies or ROOT/'DATA/04-SP30nr_rep_seq_clean_aa_freq.tsv'
    reviewed_path = args.reviewed_fasta or args.reviewed_frequencies
    for path in (sp_path,reviewed_path,args.aaindex,args.ontology,args.historical):
        if not path.is_file():raise FileNotFoundError(f'Input file not found: {path}')
    # Step 1: use the same AA20 denominator for both datasets.
    freq, sp_metadata = (read_fasta_frequencies(sp_path) if args.sp30nr_fasta else frequency_table_metadata(sp_path))
    reviewed, reviewed_metadata = (read_fasta_frequencies(reviewed_path) if args.reviewed_fasta else frequency_table_metadata(reviewed_path))
    out.mkdir(parents=True,exist_ok=True)
    comparison_metrics = compare_reference_frequencies(reviewed,freq,out)
    dataset_summary = pd.DataFrame([
        {'dataset':'Swiss-Prot reviewed', **{k:reviewed_metadata.get(k) for k in ('source_type','n_sequences','n_empty_sequences','aa20_residues','non_aa20_residues')}},
        {'dataset':'SP30nr', **{k:sp_metadata.get(k) for k in ('source_type','n_sequences','n_empty_sequences','aa20_residues','non_aa20_residues')}}
    ])
    dataset_summary.to_csv(out/'00_SwissProt_reviewed_vs_SP30nr_datasets.tsv',sep='\t',index=False)
    freq.to_csv(out/'frequences_SP30nr_utilisees.tsv',sep='\t',index=False,float_format='%.10g')
    reviewed.to_csv(out/'frequences_SwissProt_reviewed_utilisees.tsv',sep='\t',index=False,float_format='%.10g')
    print('Step 1: Swiss-Prot reviewed versus SP30nr amino-acid frequencies')
    print('Pearson r:',comparison_metrics['pearson_r_20_types'])
    print('Sequence counts:', reviewed_metadata['n_sequences'], '(reviewed),', sp_metadata['n_sequences'], '(SP30nr); None means unavailable')
    # Step 2: only SP30nr is used as the BARK background against AAindex1.
    x=freq.frequency.to_numpy()
    if np.ptp(x) == 0:raise ValueError('SP30nr frequencies are constant: AAindex1 correlations are undefined.')
    records=parse_aaindex(args.aaindex);results=[];skips=[];all_values=[]
    for fields,vals in records:
        accession=fields['H']; reason=None
        if len(vals)!=20:reason=f'Expected 20 values, found {len(vals)}'
        else:
            try:y=np.array([float(v) for v in vals],dtype=float)
            except ValueError:reason='Missing or non-numeric values'
            if reason is None and not np.isfinite(y).all():reason='Missing or non-finite values'
            if reason is None and np.std(y)==0:reason='Constant scale'
        if reason:skips.append({'accession':accession,'description':fields.get('D',''),'reason':reason});continue
        pr=stats.pearsonr(x,y); sr=stats.spearmanr(x,y)
        loo=[]
        for i in range(20):
            xx=np.delete(x,i);yy=np.delete(y,i)
            loo.append(float(stats.pearsonr(xx,yy).statistic) if np.ptp(yy)>0 and np.ptp(xx)>0 else np.nan)
        loo=np.array(loo);finite=np.isfinite(loo)
        influence=int(np.nanargmax(np.abs(loo-pr.statistic))) if finite.any() else None
        row={'accession':accession,'description':fields.get('D',''),'authors':fields.get('A',''),'article_title':fields.get('T',''),'journal':fields.get('J',''),'pmid':fields.get('R',''),'n_amino_acids':20,'pearson_r':float(pr.statistic),'pearson_p':float(pr.pvalue),'spearman_rho':float(sr.statistic),'spearman_p':float(sr.pvalue),'weighted_mean_index':float(x@y),'pearson_leave_one_out_min':float(np.nanmin(loo)) if finite.any() else np.nan,'pearson_leave_one_out_max':float(np.nanmax(loo)) if finite.any() else np.nan,'most_influential_aa':AA[influence] if influence is not None else '', 'largest_leave_one_out_change':float(np.nanmax(np.abs(loo-pr.statistic))) if finite.any() else np.nan}
        results.append(row)
        all_values.extend({'accession':accession,'aa':aa,'frequency':float(f),'index_value':float(z)} for aa,f,z in zip(AA,x,y))
    if not results:raise ValueError('No analyzable AAindex1 scales found.')
    t=pd.DataFrame(results);t['pearson_p_BH']=bh(t.pearson_p);t['spearman_p_BH']=bh(t.spearman_p)
    ontology=load_mapping(args.ontology,['scale_id','accession'],{'category':'aaontology_category','subcategory':'aaontology_subcategory'})
    hist=load_mapping(args.historical,['accession','scale_id'],{'class':'historical_class'})
    hist['historical_class']=hist.historical_class.str.strip().str.upper()
    if not set(hist.historical_class).issubset(HIST_LABELS):raise ValueError('Invalid historical class; expected A, B, C, H, P, O.')
    t=t.merge(ontology,on='accession',how='left',validate='one_to_one',indicator='_onto')
    t=t.merge(hist,on='accession',how='left',validate='one_to_one',indicator='_hist')
    t['aaontology_matched']=t['_onto'].eq('both');t['historical_matched']=t['_hist'].eq('both');t=t.drop(columns=['_onto','_hist'])
    t['historical_category']=t.historical_class.map(HIST_LABELS)
    t=t.sort_values('pearson_r',key=lambda s:s.abs(),ascending=False)
    t.to_csv(out/'AAindex1_correlations_classifications.tsv',sep='\t',index=False,float_format='%.10g')
    pd.DataFrame(skips,columns=['accession','description','reason']).to_csv(out/'AAindex1_echelles_exclues.tsv',sep='\t',index=False)
    pd.DataFrame(all_values).to_csv(out/'AAindex1_valeurs_20_aa.tsv',sep='\t',index=False,float_format='%.10g')
    for matched,label in [('aaontology_matched','AAontology'),('historical_matched','Tomii_Kanehisa')]:
        t.loc[~t[matched]].to_csv(out/f'{label}_non_appariees.tsv',sep='\t',index=False)
    for groups,name in [(['aaontology_category'],'AAontology_categories'),(['aaontology_category','aaontology_subcategory'],'AAontology_sous_categories'),(['historical_class'],'Tomii_Kanehisa_categories')]:
        summarize(t,groups).to_csv(out/(name+'_resume.tsv'),sep='\t',index=False,float_format='%.10g')
    pd.crosstab(t.historical_class,t.aaontology_category).to_csv(out/'classification_croisee.tsv',sep='\t')
    coverage=pd.DataFrame([{'classification':name,'total':len(t),'matched':int(t[col].sum()),'unmatched':int((~t[col]).sum())} for name,col in [('AAontology','aaontology_matched'),('Tomii_Kanehisa','historical_matched')]])
    coverage['matched_percent']=100*coverage.matched/coverage.total;coverage.to_csv(out/'classification_coverage.tsv',sep='\t',index=False)
    draw_hist(t,out)
    draw_top(t,all_values,out)
    for cat,name,title in [('aaontology_category','AAontology','AAontology'),('historical_class','Tomii_Kanehisa','Tomii and Kanehisa')]:
        draw_categories(t,cat,title,out/(f'02_histogrammes_{name}'));draw_boxes(t,cat,title,out/(f'03_boxplots_{name}'))
    paths={'SP30nr':sp_path,'SwissProt_reviewed':reviewed_path,'aaindex1':args.aaindex,'aaontology':args.ontology,'historical':args.historical}
    provenance={'background':'SP30nr only','comparison_metrics':comparison_metrics,'SP30nr_metadata':sp_metadata,'reviewed_metadata':reviewed_metadata,'total_records':len(records),'analyzed':len(t),'excluded':len(skips),'input_files':{k:{'path':str(p.resolve()),'sha256':sha256_file(p)} for k,p in paths.items()},'versions':{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':__import__('scipy').__version__,'matplotlib':matplotlib.__version__}}
    (out/'provenance.json').write_text(json.dumps(provenance,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(f'AAindex1: {len(records)} records; {len(t)} analyzed; {len(skips)} excluded')
    print(coverage.to_string(index=False));print(f'Results: {out.resolve()}')
    print('Note: AAontology mapping provided covers the 553 accessions in your prior analysis; unmatched scales are reported.')

if __name__=='__main__':
    try:main()
    except (ValueError,FileNotFoundError,KeyError) as exc:sys.exit(f'Error: {exc}')
