"""Freeze the focused Version1-based study before new recovery outcomes."""
import datetime,gzip,json,platform,sys
from pathlib import Path
import numpy as np
from final_study.methods import fasta
from final_study.queries import make_families,instance,save_families
from final_study.run import ROOT,read,dump,digest

def main():
 dest=ROOT/'outputs/final/protocol.json'
 if dest.exists():raise FileExistsError('Already frozen')
 cal=ROOT/'outputs/final/calibration';cfgs=read(cal/'configs.json')
 refpath='outputs/final/data/reference.fasta';ref=fasta(ROOT/refpath)
 families=make_families(ref,[0,len(ref)],1000,9412073101,max_length=250)
 family_path='outputs/final/query_families/wuhan.jsonl';save_families(ROOT/family_path,families)
 querypath=ROOT/'outputs/final/query_families/queries.jsonl.gz'
 with querypath.open('wb') as raw:
  with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0) as f:
   for family in families:
    for length in [50,150,250]:
     for p in [0,.005,.04,.10,.20]:
      q,events=instance(family,length,p)
      row=dict(family_id=family['family_id'],source_start=family['source_start'],length=length,p=p,query=q,
               source=family['source'][:length],substitutions=[dict(query_position=i,before=family['source'][i],after=q[i]) for i in events],
               ancestry='source_start+i for every query position i')
      f.write((json.dumps(row,separators=(',',':'))+'\n').encode())
 contexts={'wuhan':dict(reference=refpath,calibration='outputs/final/calibration',evaluation_region=[0,len(ref)],
      config_ids=[c['id'] for c in cfgs if c['primary']],representation_config_ids=[c['id'] for c in cfgs],
      n_families=1000,seed=9412073101,max_source_length=250,query_lengths=[50,150,250],primary_query_length=150,
      substitution_rates=[0,.005,.04,.10,.20],families_path=family_path,expected_per_config_rows=15000)}
 paths=[p for p in (ROOT/'final_study').glob('*.py') if not p.name.startswith('test')]
 paths += [ROOT/'seed_algorithms'/n for n in ['minimizer.py','syncmer.py','bpe.py','experiment_core.py','study.py']]
 for d in ['outputs/final/calibration','outputs/final/data','outputs/final/query_families','outputs/final/alignment','maps']:
  paths += [p for p in (ROOT/d).rglob('*') if p.is_file()]
 paths += [ROOT/'covid_genomes/ncbi_dataset/data/genomic.fna',ROOT/'divergence.tsv',ROOT/'research/final/protocol.md',ROOT/'outputs/final/statistics/statistical_plan.json']
 protocol=dict(version='group-final1.0',status='FROZEN before new recovery outcomes',frozen_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
   reference=refpath,reference_accession='NC_045512.2',cohort_fasta='covid_genomes/ncbi_dataset/data/genomic.fna',divergence_tsv='divergence.tsv',
   configs_path='outputs/final/calibration/configs.json',bpe_model='outputs/final/calibration/bpe_merges.json',
   natural_primary_view='aligned_support',map_accessions=['PZ765866.1','MN996532.2'],contexts=contexts,
   input_hashes={str(p.relative_to(ROOT)):digest(p) for p in paths},
   source_sampling='uniform complete250bpstarts withreplacement; same-start prefixes; independent families, nestedsubstitutionmasks acrossrates',
   bpe_training='whole indexedreference; min_count2; actual950 learnedrules; referenceadapted',orientation='forward',
   matching='eachwithin10%nominal target andmax/min<=1.10; jointdensity-only constrained selection; failedbudget retained unmatched',
   recovery='five exclusive feasible-offset outcomes; truth used onlyafterranking; all queries denominator',
   statistics=dict(individual='Wilson95%',paired='conservative exact discordant-proportion Bonferroni95%',bootstrap=1000,bootstrap_seed=771934),
   pilot_decision='5calibrationfamilies; all8configs; meanperquery0.0010–0.0033seconds; 1000finalfamilies and50/250supplementary lengths feasible',
   no_ecoli=True,no_external_training=True,no_indel_offset=True,
   environment=dict(python=sys.version,numpy=np.__version__,platform=platform.platform()))
 dump(dest,protocol);print('Frozen',digest(dest),'120000method-query rows;15000distinctpaired queries')
if __name__=='__main__':main()
