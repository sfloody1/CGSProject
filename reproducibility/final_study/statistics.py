"""Prospective family-paired descriptive analysis of V3 source recovery.

No significance tests, tuning, outcome-based exclusions, or independent-seed
resampling. Individual cells contain one outcome per independently sampled
query family. Families remain paired across all configurations, query lengths
and mutation rates within each reference, but never across references.

AI-assisted implementation; see research/final/ai_usage.md. This module implements
the declared estimands rather than certifying scientific generalizability.
"""
import argparse
from array import array
from collections import defaultdict
import csv
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta, norm

from final_study.offsets import CATEGORIES

BOOTSTRAPS = 1000
BOOTSTRAP_SEED = 771934
FLAGS = tuple(CATEGORIES) + ("correct_among_top", "no_seed", "no_hit", "infeasible_only")
WORKLOAD = ("hit_pairs", "candidate_positions", "raw_candidate_offsets", "feasible_candidate_offsets")
VALUE_COLUMNS = FLAGS + WORKLOAD
COL = {key:i for i,key in enumerate(VALUE_COLUMNS)}
CELL_COLUMNS = ("context", "budget", "config_id", "method", "training_regime", "query_length", "p")

STATISTICAL_PLAN = {
    "status": "prospectively specified before final outcome analysis",
    "unit": "entire independently sampled query family, conditional on the reference and sampling region",
    "cell": list(CELL_COLUMNS),
    "recovery_denominator": "all eligible families, including no-seed, no-hit, ties and incorrect recovery",
    "recovery_individual": "Wilson two-sided 95% interval, one binary outcome per family per cell",
    "recovery_difference": "Reference-adapted BPE minus every prespecified fixed-length control; no equivalence or superiority claim from descriptive estimates",
    "paired_interval": "Conservative exact bound on p10-p01: [L10-U01,U10-L01]. Each discordant marginal uses a two-sided 97.5% Clopper-Pearson interval (each tail 0.0125); Bonferroni gives at least 95% simultaneous coverage for the two discordant marginals within a comparison. Handles zero discordances without zero-width intervals.",
    "workload_point": "unconditional arithmetic mean, median and linear-interpolated 95th percentile",
    "workload_uncertainty": "family bootstrap percentile 95% intervals for means, paired mean differences, and ratios of means; no tail-quantile interval claimed",
    "bootstrap_replicates": BOOTSTRAPS,
    "bootstrap_seed": BOOTSTRAP_SEED,
    "bootstrap_coupling": "one multinomial family-weight matrix per context reused across every cell; stable SHA256 context-derived seed; no cross-reference pairing",
    "undefined_ratio": "ratio undefined if control mean zero; bootstrap ratio CI undefined if any denominator draw is zero, with valid-draw count reported; no removal of draws",
    "multiplicity": "no formal hypothesis tests or significance/superiority/equivalence decisions; reported intervals are per-estimand and are not simultaneous across the full experiment grid",
    "no_equivalence": "near-equal observed recovery is not evidence of equivalence or noninferiority",
    "validation": "reject duplicate family/cell rows, unequal family sets, invalid category partitions, missing metrics and impossible workload counts",
    "scope": "conditional simulation sampling uncertainty; two reference contexts do not constitute biological-population replication",
    "ars_guide": "experiment-agent/references/statistical_interpretation_guide.md, inspected; scientific interpretation takes precedence over generic effect-size/significance templates",
}


def write_plan(path):
    """Write or verify identical plan; never silently replace a frozen plan."""
    path = Path(path)
    text = json.dumps(STATISTICAL_PLAN, indent=2, sort_keys=True) + "\n"
    if path.exists() and path.read_text() != text:
        raise ValueError("An existing statistical plan differs; explicit amendment required")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def wilson(successes, n, confidence=.95):
    if not (isinstance(successes, (int,np.integer)) and isinstance(n, (int,np.integer))
            and 0 <= successes <= n and 0 < confidence < 1):
        raise ValueError("Wilson interval requires integer 0 <= successes <= n and a valid confidence")
    if not n:
        return None, None
    z = float(norm.ppf((1+confidence)/2))
    p = successes/n
    denominator = 1 + z*z/n
    center = (p+z*z/(2*n))/denominator
    half = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/denominator
    return max(0., center-half), min(1., center+half)


def clopper_pearson(successes, n, tail=.0125):
    if not (isinstance(successes, (int,np.integer)) and isinstance(n, (int,np.integer))
            and 0 <= successes <= n and 0 < tail < .5):
        raise ValueError("Exact interval requires valid integer counts and tail probability")
    if not n:
        return None, None
    lower = 0. if successes == 0 else float(beta.ppf(tail, successes, n-successes+1))
    upper = 1. if successes == n else float(beta.ppf(1-tail, successes+1, n-successes))
    return lower, upper


def paired_recovery(first, second):
    """Conservative exact paired probability difference with all discordances."""
    a,b = np.asarray(first),np.asarray(second)
    if a.ndim != 1 or b.shape != a.shape or not len(a) or np.any((a!=0)&(a!=1)) or np.any((b!=0)&(b!=1)):
        raise ValueError("Paired binary arrays must have the same positive length")
    n = len(a)
    n10 = int(np.count_nonzero((a==1)&(b==0)))
    n01 = int(np.count_nonzero((a==0)&(b==1)))
    n11 = int(np.count_nonzero((a==1)&(b==1)))
    n00 = n - n10 - n01 - n11
    l10,u10 = clopper_pearson(n10,n)
    l01,u01 = clopper_pearson(n01,n)
    return dict(n=n,first_only=n10,second_only=n01,both=n11,neither=n00,
                first_successes=int(a.sum()),second_successes=int(b.sum()),
                difference=(n10-n01)/n,ci_lower=max(-1.,l10-u01),ci_upper=min(1.,u10-l01))


def bootstrap_weights(n, context, replicates=BOOTSTRAPS, seed=BOOTSTRAP_SEED):
    """Multinomial counts are exactly family-with-replacement resampling."""
    if n <= 0 or replicates <= 0:
        raise ValueError("Positive families and replicates required")
    context_seed = int.from_bytes(hashlib.sha256(str(context).encode()).digest()[:4],"little")
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([seed,context_seed])))
    return rng.multinomial(n,np.full(n,1/n),size=replicates).astype(np.int32)


def bootstrap_means(values, weights):
    values,weights=np.asarray(values,dtype=float),np.asarray(weights)
    if values.ndim==1:values=values[:,None]
    if (values.ndim!=2 or weights.ndim!=2 or weights.shape[1]!=values.shape[0] or
            not len(values) or not np.all(np.isfinite(values)) or np.any(weights<0) or
            np.any(weights!=np.floor(weights)) or np.any(weights.sum(axis=1)!=len(values))):
        raise ValueError("Bootstrap weights must resample exactly all eligible families")
    return weights @ values / len(values)


def percentile_interval(values):
    a=np.asarray(values,dtype=float)
    if a.ndim != 1 or not len(a) or not np.all(np.isfinite(a)):
        return None,None
    lower,upper=np.quantile(a,[.025,.975],method="linear")
    return float(lower),float(upper)


def paired_workload(first, second, first_bootstrap, second_bootstrap):
    a,b=np.asarray(first,dtype=float),np.asarray(second,dtype=float)
    ba,bb=np.asarray(first_bootstrap,dtype=float),np.asarray(second_bootstrap,dtype=float)
    if a.ndim!=1 or a.shape!=b.shape or not len(a) or ba.ndim!=1 or ba.shape!=bb.shape:
        raise ValueError("Workload arrays and paired bootstrap arrays must agree")
    if np.any(a<0) or np.any(b<0) or not all(np.all(np.isfinite(x)) for x in (a,b,ba,bb)):
        raise ValueError("Workload must be finite and nonnegative")
    ma,mb=float(a.mean()),float(b.mean())
    low,high=percentile_interval(ba-bb)
    valid=bb>0
    ratio=ma/mb if mb>0 else None
    # Do not condition on a nonzero bootstrap denominator by dropping draws.
    rl,rh=percentile_interval(ba/bb) if np.all(valid) else (None,None)
    return dict(first_mean=ma,second_mean=mb,difference=ma-mb,
                difference_ci_lower=low,difference_ci_upper=high,
                ratio=ratio,ratio_ci_lower=rl,ratio_ci_upper=rh,
                ratio_valid_bootstrap_draws=int(valid.sum()),bootstrap_draws=len(bb))


@dataclass
class Cell:
    key: tuple
    families: tuple
    values: np.ndarray


def _float(value,name):
    try:value=float(value)
    except (ValueError,TypeError):raise ValueError(f"Invalid numeric {name}") from None
    if not math.isfinite(value):raise ValueError(f"Nonfinite {name}")
    return value


def normalize_row(row):
    row=dict(row)
    for old,new in (("reference","context"),("training","training_regime"),
                    ("raw_offsets","raw_candidate_offsets"),("feasible_offsets","feasible_candidate_offsets")):
        if new not in row and old in row:row[new]=row[old]
    required=set(CELL_COLUMNS)|set(VALUE_COLUMNS)|{"family_id"}
    missing=required-set(row)
    if missing:raise ValueError("Missing required columns: "+", ".join(sorted(missing)))
    if not row["context"] or not row["config_id"] or not row["budget"] or not str(row["family_id"]):
        raise ValueError("Empty context/configuration/budget/family identity")
    length=_float(row["query_length"],"query_length")
    p=_float(row["p"],"p")
    if length!=int(length) or length<=0 or not 0<=p<=1:raise ValueError("Invalid condition")
    key=tuple(row[k] for k in CELL_COLUMNS[:5])+(int(length),p)
    values=[_float(row[k],k) for k in VALUE_COLUMNS]
    for flag in FLAGS:
        if values[COL[flag]] not in (0.,1.):raise ValueError("Nonbinary outcome "+flag)
    if sum(values[COL[k]] for k in CATEGORIES)!=1:
        raise ValueError("Five recovery categories must sum to one")
    if values[COL["correct_among_top"]]!=values[COL["unique_correct"]]+values[COL["tie_includes_correct"]]:
        raise ValueError("Top inclusion must equal unique-correct plus correct-containing ties")
    hits,positions,raw,feasible=[values[COL[k]] for k in WORKLOAD]
    if any(v<0 or v!=math.floor(v) for v in (hits,positions,raw,feasible)) or not feasible<=raw<=hits or positions>hits:
        raise ValueError("Workload counts violate exact-hit/candidate bounds")
    no_seed,no_hit,infeasible=[values[COL[k]] for k in ("no_seed","no_hit","infeasible_only")]
    if no_hit!=int(hits==0) or no_seed>no_hit or infeasible!=int(hits>0 and feasible==0):
        raise ValueError("No-hit/no-seed/infeasible accounting is inconsistent")
    if values[COL["no_feasible"]]!=int(feasible==0):raise ValueError("No-feasible outcome inconsistent")
    return key,str(row["family_id"]),values


def collect_cells(rows):
    """Store numeric data compactly and reject lost/duplicated paired families."""
    buffers={}
    for row in rows:
        key,family,values=normalize_row(row)
        if key not in buffers:buffers[key]=([],array("d"))
        families,numeric=buffers[key]
        families.append(family);numeric.extend(values)
    cells=[];context_families={}
    for key,(families,numeric) in sorted(buffers.items()):
        if len(families)!=len(set(families)):raise ValueError(f"Duplicate family/cell row: {key}")
        order=np.argsort(np.asarray(families),kind="stable")
        ordered=tuple(families[int(i)] for i in order)
        values=np.frombuffer(numeric,dtype=float).reshape(-1,len(VALUE_COLUMNS))[order].copy()
        if key[0] in context_families and ordered!=context_families[key[0]]:
            raise ValueError(f"Unequal eligible family sets within reference {key[0]}; no silent complete-case exclusion")
        context_families[key[0]]=ordered
        cells.append(Cell(key,ordered,values))
    if not cells:raise ValueError("No final per-query records supplied")
    return cells


def analyze_cells(cells,replicates=BOOTSTRAPS,seed=BOOTSTRAP_SEED):
    aggregates=[];paired=[]
    grouped=defaultdict(list)
    for cell in cells:grouped[cell.key[0]].append(cell)
    for context,members in sorted(grouped.items()):
        families=members[0].families;n=len(families)
        if any(c.families!=families for c in members):raise ValueError("Family pairing changed")
        weights=bootstrap_weights(n,context,replicates,seed)
        # One matrix multiply per context preserves common family weights while
        # avoiding separate Python resampling loops for each experimental cell.
        workload=np.concatenate([c.values[:,[COL[k] for k in WORKLOAD]] for c in members],axis=1)
        boot=bootstrap_means(workload,weights)
        boot_by_key={}
        for ci,cell in enumerate(members):
            row=dict(zip(CELL_COLUMNS,cell.key));row["eligible_families"]=n
            b=boot[:,ci*len(WORKLOAD):(ci+1)*len(WORKLOAD)]
            boot_by_key[cell.key]=b
            for flag in FLAGS:
                count=int(cell.values[:,COL[flag]].sum())
                lo,hi=wilson(count,n)
                row.update({flag+"_numerator":count,flag+"_fraction":count/n,
                            flag+"_ci_lower":lo,flag+"_ci_upper":hi})
            for j,metric in enumerate(WORKLOAD):
                values=cell.values[:,COL[metric]]
                lo,hi=percentile_interval(b[:,j])
                row.update({metric+"_sum":int(values.sum()),metric+"_mean":float(values.mean()),
                            metric+"_median":float(np.median(values)),
                            metric+"_p95":float(np.quantile(values,.95,method="linear")),
                            metric+"_mean_ci_lower":lo,metric+"_mean_ci_upper":hi})
            aggregates.append(row)
        for first in members:
            if first.key[3]!="bpe" or first.key[4] not in ("external","reference_adapted"):continue
            comparators=[c for c in members if c.key[1]==first.key[1] and c.key[5:]==first.key[5:]
                         and (c.key[3]!="bpe" or c.key[4]=="contained")]
            for second in comparators:
                row={"context":context,"budget":first.key[1],"query_length":first.key[5],"p":first.key[6],
                     "first_config_id":first.key[2],"second_config_id":second.key[2],
                     "comparison_type":"training_sensitivity" if second.key[3]=="bpe" else "fixed_length_control",
                     "eligible_families":n}
                for endpoint in ("unique_correct","correct_among_top"):
                    result=paired_recovery(first.values[:,COL[endpoint]],second.values[:,COL[endpoint]])
                    row.update({endpoint+"_"+k:v for k,v in result.items()})
                for j,metric in enumerate(WORKLOAD):
                    result=paired_workload(first.values[:,COL[metric]],second.values[:,COL[metric]],
                                           boot_by_key[first.key][:,j],boot_by_key[second.key][:,j])
                    row.update({metric+"_"+k:v for k,v in result.items()})
                paired.append(row)
    return aggregates,paired


def _write_csv(path,rows):
    with Path(path).open("w",newline="") as handle:
        if rows:
            writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def _input_files(inputs):
    files=[];skipped=[]
    for source in inputs:
        path=Path(source)
        candidates=sorted(path.rglob("*.csv")) if path.is_dir() else [path]
        for candidate in candidates:
            with candidate.open(newline="") as handle:
                fields=next(csv.reader(handle),[])
            if "family_id" in fields and "config_id" in fields:files.append(candidate)
            elif path.is_dir():skipped.append(str(candidate))
            else:raise ValueError("Explicit CSV is not a per-family outcome file: "+str(candidate))
    unique={str(path.resolve()):path for path in files}
    return list(unique.values()),skipped


def run(inputs,output,replicates=BOOTSTRAPS,seed=BOOTSTRAP_SEED):
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    plan=output/"statistical_plan.json"
    if not plan.exists():
        raise ValueError("Write the prospective plan with --plan-only before final outcome analysis")
    write_plan(plan)
    if replicates!=BOOTSTRAPS or seed!=BOOTSTRAP_SEED:
        raise ValueError("Analysis must use the frozen bootstrap count and seed")
    for name in ("aggregate.csv","paired.csv","analysis_receipt.json"):
        if (output/name).exists():raise ValueError("Refusing to overwrite prior statistical evidence: "+name)
    files,skipped=_input_files(inputs)
    hashes={str(path):hashlib.sha256(path.read_bytes()).hexdigest() for path in files}
    def rows():
        for path in files:
            with path.open(newline="") as handle:yield from csv.DictReader(handle)
    cells=collect_cells(rows())
    aggregates,paired=analyze_cells(cells,replicates,seed)
    _write_csv(output/"aggregate.csv",aggregates);_write_csv(output/"paired.csv",paired)
    report="""# Statistical validation\n\nVerification status: ANALYZED. Numerical oracle/unit checks are recorded separately; this run alone is not an independent reproduction.\n\nThe unit is the complete query family. Wilson intervals apply to one outcome per family within each condition. Paired recovery bounds use exact discordant-probability intervals and a Bonferroni construction; they are conservative. Workload confidence intervals resample complete paired families. All intervals concern the specified reference and source-sampling distribution. No hypothesis tests, equivalence tests or biological-population confidence claims are made. Intervals are not multiplicity-adjusted across all experimental cells.\n\n## ARS statistical fallacy scan (11/11 considered)\n\n| Concern | Check and scope |\n|---|---|\n| Simpson's paradox | Each reference, density, length and substitution rate is reported separately; no pooled cross-condition ranking. |\n| Ecological fallacy | Families, seeds and genomes are distinct units; no genome-population inference from family counts. |\n| Berkson's/selection bias | All eligible query outcomes retained; the defined callable/evaluation-region sampling restriction remains a limitation. |\n| Collider bias | No adjustment or selection on recovery, hit count or vote support; calibration-only configuration selection must be independently audited. |\n| Base-rate neglect | All queries have a known source; these results do not measure unrelated-query rejection or clinical diagnostic performance. |\n| Regression to the mean | No test-outcome-selected worst/best cases or before/after improvement claim; test-set operating frontiers are descriptive. |\n| Survivorship bias | Enforced complete family sets and failure-category accounting retain no-seed/no-hit/incorrect/tied outcomes. |\n| Look-elsewhere effect | Complete supplied condition grid reported; no formal significance claims. Completeness against the frozen grid requires a separate manifest audit. |\n| Garden of forking paths | Prospective statistical plan stored before analysis; outcome-dependent amendments require explicit separate documentation. |\n| Correlation versus causation | Viral/bacterial differences confound size, composition and repetition; training regimes change model and length distributions. |\n| Reverse causality | Simulated source/mutations precede ranking; no causal claim inferred from observational natural-genome correlations. |\n\nZero or few discordances produce nondegenerate conservative paired intervals. Zero bootstrap workload denominators are reported as undefined ratios without deleting those resamples. Median and p95 are descriptive point summaries, not confidence bounds.\n"""
    (output/"statistical_validation.md").write_text(report)
    receipt={"status":"ANALYZED","input_sha256":hashes,"skipped_nonquery_csv":skipped,
             "cell_count":len(cells),"paired_comparison_count":len(paired),
             "query_config_rows":sum(len(c.families) for c in cells),
             "plan_sha256":hashlib.sha256(plan.read_bytes()).hexdigest(),
             "code_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             "bootstrap_replicates":replicates,"bootstrap_seed":seed,
             "contexts":sorted({c.key[0] for c in cells}),
             "output_sha256":{name:hashlib.sha256((output/name).read_bytes()).hexdigest()
                              for name in ("aggregate.csv","paired.csv","statistical_validation.md")}}
    (output/"analysis_receipt.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    return receipt


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",action="append",default=[])
    parser.add_argument("--output",required=True)
    parser.add_argument("--plan-only",action="store_true")
    args=parser.parse_args()
    if args.plan_only:
        write_plan(Path(args.output)/"statistical_plan.json")
        print("Prospective statistical plan saved; no outcomes read.")
    else:
        print(json.dumps(run(args.input,args.output),sort_keys=True))


if __name__=="__main__":main()
