"""Portable summary calculations for the reported HG002 benchmark tables.

F1 inputs to depth_response are fractions (0--1); loss/gain outputs are pp.
No raw-read calling, missing-point imputation or inferential statistics occur here.
"""
import math
import statistics

PRIMARY_SERIES=('SNV','cuteSV','Sniffles2','sawfish','SVDSS')
ALL_SERIES=('SNV','INDEL','cuteSV','Sniffles2','sawfish','SVDSS')

def harmonic_f1(precision,recall):
    if not 0<=precision<=1 or not 0<=recall<=1:
        raise ValueError('Precision and recall must be fractions')
    return 2*precision*recall/(precision+recall) if precision+recall else 0.0

def depth_response(observations,required=PRIMARY_SERIES,tolerance_pp=1.0):
    """observations: series -> {nominal depth: observed F1 fraction}.

    Absent keys are missing. Each series has its own observed maximum.
    Eligibility requires all requested series and does not require all higher
    depths to pass. The complete series are dependent HG002 observations.
    """
    peaks={s:max(v.values()) for s,v in observations.items() if v}
    if any(not math.isfinite(f) or not 0<=f<=1 for v in observations.values() for f in v.values()):
        raise ValueError('F1 must be finite and between zero and one')
    depths=sorted({d for v in observations.values() for d in v})
    losses={s:{d:100*(peaks[s]-f) for d,f in v.items()} for s,v in observations.items()}
    records=[]
    for d in depths:
        complete=all(d in losses.get(s,{}) for s in required)
        worst=max(losses[s][d] for s in required) if complete else None
        records.append({'depth':d,'complete':complete,'worst_loss_pp':worst,
                        'passes':complete and worst<=tolerance_pp+1e-10})
    passed=[r['depth'] for r in records if r['passes']]
    return {'required_series':list(required),'tolerance_pp':tolerance_pp,
            'first_passing_tested_depth':min(passed) if passed else None,
            'eligibility':records,'loss_pp':losses}

def adjacent_gains(observations,depths):
    """Use the tested depth grid, preserving missing endpoints."""
    records=[]
    for a,b in zip(depths,depths[1:]):
        gains={s:100*(v[b]-v[a])*5/(b-a) for s,v in observations.items() if a in v and b in v}
        sv=[gains[s] for s in PRIMARY_SERIES[1:] if s in gains]
        records.append({'from_depth':a,'to_depth':b,'gain_pp_per_5x':gains,
                        'sv_available_callers':len(sv),
                        'sv_median_pp_per_5x':statistics.median(sv) if len(sv)==4 else None,
                        'sv_min_pp_per_5x':min(sv) if len(sv)==4 else None,
                        'sv_max_pp_per_5x':max(sv) if len(sv)==4 else None})
    return records

def aggregate_phasing(switches,assessed_pairs,hamming,evaluated_markers):
    """Sum counts before dividing; never average per-chromosome rates."""
    return {'switch_rate':sum(switches)/sum(assessed_pairs) if sum(assessed_pairs) else None,
            'blockwise_hamming_rate':sum(hamming)/sum(evaluated_markers) if sum(evaluated_markers) else None}
