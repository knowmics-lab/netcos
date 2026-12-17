#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Stop reason of the failed trials behind the not-approved repoDB pairs, and the
L-DDDEP labels (LINCS Drug Disease Differential Expression Pairs, working name)
of every drug-disease pair of the 04_ table.

Design
------
- 'DetailedStatus' of repoDB v2 (conf.REPODB_FILE) is the ClinicalTrials.gov
  "Why Study Stopped" text of each failed (Terminated / Withdrawn / Suspended)
  record. Texts are compared after collapsing whitespace.
- Stop reason of a text, two curated inputs in this slug's output folder:
  1. WHY_STOPPED_FILE (why_stopped, stop_reason, note): one category per
     distinct text. The texts of the not-approved pairs at >= 10 Psamples come
     from one LLM-assisted pass cross-checked against keyword rules
     (disagreements resolved by hand); the texts added for the pairs at 5-9
     Psamples are a single pass, not reviewed (see 'note'). Categories:
     efficacy, safety, efficacy_and_safety, interim_unspecified, recruitment,
     business_funding, regulatory_admin, covid, other_evidence,
     indirect_evidence, completed_not_failure, unclear.
  2. REVIEW_FILE (why_stopped, ..., lorenzo): Lorenzo's decisions on the
     doubtful texts (other_evidence and stops that read as positive). The
     first word of 'lorenzo' is the decision and overrides the category:
     uninformative, completed_not_failure, negative_efficacy_external
     (-> indirect_evidence, not a negative), negative_safety_external
     (-> safety_external, a negative).
  Records without text are 'missing'; texts in neither file 'not_curated'.
- Trial class (trial_class) from the final stop reason:
  efficacy / safety / efficacy_and_safety / safety_external -> negative_<reason>;
  indirect_evidence and completed_not_failure kept as such; every other
  category -> uninformative; missing and not_curated kept as such.
- Psamples of a pair (psamples): the smaller arm (case or control) of the
  largest signature dataset of the disease, max over DiSignAtlas and CREEDS
  (columns dsa_/creeds_biggest_ctrl_case of the 04_ table; 'ctrl|case', one
  pair of numbers per tied dataset). max_psamples of 04_ is its threshold bin.
- Names of a drug: every repoDB drug_name of its drugbank_id, its LINCS
  pert_inames (lincs_pert_inames), the EXTRA_SYNONYMS of these names (brand
  names and codes) and the '-ate' form of '-ic acid' names; lowercase. A name
  matches an intervention when it appears as a whole word in its name or
  otherNames.
- Interventions of the record CTGOV_DIR/<NCT>.json
  (protocolSection.armsInterventionsModule): placebo interventions ('placebo',
  'matching placebo', '<drug> placebo') are dropped; names such as
  'X/placebo' or 'X or placebo' are kept. intervention_flags marks the
  matched interventions that are combined ('combined': '/', '+', 'and', ',')
  or include a placebo ('with_placebo').
- A drug is in an arm when a matched intervention lists the arm in its
  armGroupLabels or the arm lists the intervention in its interventionNames.
  drug_arm_role = the types of the arms holding the drug, sorted and joined
  with '|'; trial_arm_types = the types of all the arms.
  'unknown' when no intervention matches (or matches no arm); 'no_arms' when
  the record is missing or has no arm groups, except a record without arm
  groups and with one intervention that matches: 'single_intervention'.
  enrollment = designModule.enrollmentInfo.count.
- Drug under test (drug_under_test). EXPERIMENTAL arms whose label contains
  'placebo' are treated as PLACEBO_COMPARATOR. With EXPERIMENTAL arms: the
  drug is in an EXPERIMENTAL arm and absent from at least one comparator
  (non-EXPERIMENTAL) arm, or in an EXPERIMENTAL arm of a trial without
  comparator arms. Without EXPERIMENTAL arms: the drug is in some but not all
  arms, or is the only intervention. A record without arm groups whose
  interventions match ('no_arm_groups') counts as without comparator arms.
  A drug present in every arm is background (False).
  'review' instead of True when (a) the trial has no comparator arm and more
  than one drug intervention (or a combined one) and no name of the drug
  appears as a whole word in the official or brief title; (b) the trial is a
  pharmacokinetic / interaction / bioequivalence / healthy-volunteer study
  (PK_WORDS in the title, or healthy volunteers in a phase 1 trial;
  intervention_flags 'pk_or_interaction') and the drug is not the first drug
  intervention named in the title. matched_names = the names that matched.
- A trial counts as negative (counts_as_negative) when its trial class is
  negative_* and drug_under_test is True ('review' does not count). Trials with role 'unknown' or
  'no_arms' follow UNKNOWN_ROLE_POLICY: 'keep_negative' counts them as
  negative when their class is negative_*, 'exclude' never does.
- L-DDDEP label of a pair (ldddep_label): 'positive' for repoDB approved,
  'conflict' for conflict pairs, and for not-approved pairs 'negative' if at
  least one of its trials (any status) counts as negative, else 'excluded'.
  ldddep_negative_reasons lists the trial classes of the trials that count.
  ldddep_label_any_arm is the same label with every negative_* trial counted
  whatever the arm role.
- Pair stop classes of the previous version, kept unchanged (computed on the
  category of WHY_STOPPED_FILE before the review; trial_stop_reasons too):
  pair_stop_class = the first of efficacy_and_safety, efficacy, safety,
  interim_unspecified among the pair's trials, else 'non_clinical' if at
  least one trial has a non-clinical reason, else 'unknown'; empty for
  approved pairs. clinical_stop_enrolled = the same on Terminated and
  Suspended trials only. all_withdrawn = every failed trial is Withdrawn.

Inputs
------
- conf.REPODB_FILE.
- OUT_DIR/repodb_signature_lincs_pairs.tsv (from 04_).
- OUT_DIR/repodb_why_stopped_classification.tsv (curated by hand).
- OUT_DIR/review_other_evidence_and_positive_stops.tsv (Lorenzo's decisions).
- CTGOV_DIR = DATA_DIR/ClinicalTrials/studies/<NCT>.json (from 06a_).

Outputs (OUT_DIR = OOUT_DIR/validations/drug_disease_pairs_validation/)
----------------------------------------------------------------------
- ldddep_pairs_by_trial.tsv : THE L-DDDEP DATASET. One row per (pair, failed
  trial); approved pairs have one row with empty trial columns. Pair columns
  (drug, disease, psamples, repoDB label, ldddep_label, LINCS mapping) and
  trial columns (NCT, status, phase, why_stopped full text, stop_reason,
  label_source, lorenzo_decision, trial_class, drug_arm_role, trial_arm_types,
  drug_under_test, intervention_flags, matched_names, enrollment, counts_as_negative).
- ldddep_under_test_review.tsv : the (pair, trial) rows with a negative_*
  trial class and drug_under_test = 'review'.
- ldddep_negative_to_nonnegative_review.tsv : the (pair, trial) rows of the
  pairs labelled negative by ldddep_label_any_arm and not by ldddep_label.
- ldddep_summary.tsv : labelled pairs, diseases and drugs at >= 5/10/20/50 Psamples.
- repodb_stop_reason_by_trial.tsv, repodb_signature_lincs_pairs_stop_reason.tsv,
  repodb_stop_reason_summary_ge10Psamples.tsv : as in the previous version
  (the pair table also gains psamples, ldddep_label, ldddep_negative_reasons).

Usage
-----
    PYTHONPATH=. python validations/drug_disease_pairs_validation/06_repodb_stop_reason.py   (from src/)
"""

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(SRC_DIR))

from conf import REPODB_FILE, OOUT_DIR, DATA_DIR

SLUG = "drug_disease_pairs_validation"
OUT_DIR = OOUT_DIR / "validations" / SLUG
WHY_STOPPED_FILE = OUT_DIR / "repodb_why_stopped_classification.tsv"
REVIEW_FILE = OUT_DIR / "review_other_evidence_and_positive_stops.tsv"
CTGOV_DIR = DATA_DIR / "ClinicalTrials" / "studies"
UNKNOWN_ROLE_POLICY = "keep_negative"   # 'keep_negative' | 'exclude', for roles unknown / no_arms
DRUG_TYPES = {'DRUG', 'BIOLOGICAL', 'COMBINATION_PRODUCT', 'DIETARY_SUPPLEMENT', 'GENETIC'}
PK_WORDS = r'interaction|pharmacokinetic|bioequivalen|bioavailab|healthy (volunteer|subject|participant|adult)'
# brand names, codes and synonyms used in trial records and absent from repoDB / LINCS names
EXTRA_SYNONYMS = {'azithromycin': ['zithromax'], 'docetaxel': ['taxotere'], 'everolimus': ['rad001', 'rad-001'],
                  'bortezomib': ['ps-341', 'velcade'], 'glyburide': ['glibenclamide'], 'glibenclamide': ['glyburide'],
                  'niacin': ['nicotinic acid', 'niaspan']}
PSAMPLES = 10
THRESHOLDS = [5, 10, 20, 50]
CLINICAL = ['efficacy_and_safety', 'efficacy', 'safety', 'interim_unspecified']
NON_CLINICAL = {'recruitment', 'business_funding', 'regulatory_admin', 'covid', 'other_evidence'}
REVIEW_DECISION = {'uninformative': 'uninformative', 'completed_not_failure': 'completed_not_failure',
                   'negative_efficacy_external': 'indirect_evidence', 'negative_safety_external': 'safety_external'}
NEGATIVE = {'efficacy': 'negative_efficacy', 'safety': 'negative_safety',
            'efficacy_and_safety': 'negative_efficacy_and_safety', 'safety_external': 'negative_safety_external'}
KEEP = {'indirect_evidence', 'completed_not_failure', 'missing', 'not_curated'}
PAIR_COLS = ['drugbank_id', 'drug_name', 'ind_id', 'ind_name', 'psamples', 'max_psamples', 'label',
             'ldddep_label', 'ldddep_negative_reasons', 'ldddep_label_any_arm', 'n_failed_trials',
             'signature_databases',
             'lincs_pert_inames', 'lincs_n_signatures', 'lincs_n_cell_lines']
TRIAL_COLS = ['NCT', 'status', 'phase', 'why_stopped', 'stop_reason', 'label_source', 'lorenzo_decision', 'trial_class',
              'drug_arm_role', 'trial_arm_types', 'drug_under_test', 'intervention_flags', 'matched_names',
              'enrollment', 'counts_as_negative']


def norm(s):
    return s.astype('string').str.replace(r'\s+', ' ', regex=True).str.strip()


def pair_class(reasons):
    for c in CLINICAL:
        if c in reasons:
            return c
    return 'non_clinical' if NON_CLINICAL & set(reasons) else 'unknown'


def smaller_arm(cell):
    if pd.isna(cell):
        return np.nan
    v = [int(x) for x in str(cell).split('|')]
    assert len(v) % 2 == 0, f'odd number of sample sizes: {cell}'
    return max(min(v[i], v[i + 1]) for i in range(0, len(v) - 1, 2))



def name_variants(names):
    """Lowercase names plus their EXTRA_SYNONYMS and the '-ate' form of '-ic acid' names."""
    out = set()
    for n in names:
        if pd.isna(n) or not str(n).strip():
            continue
        n = str(n).lower().strip()
        out |= {n, *EXTRA_SYNONYMS.get(n, ())}
        if n.endswith('ic acid'):
            out.add(n[:-len('ic acid')] + 'ate')
    return out


def has_name(names, text):
    """True if one of names appears in text as a whole word (case-insensitive)."""
    text = text.lower()
    return any(re.search(r'(?<![a-z0-9])' + re.escape(n) + r'(?![a-z0-9])', text) for n in names)


def is_placebo(name):
    """'placebo', 'matching placebo', '<drug> placebo' and the like, but not 'X/placebo' or 'X or placebo'."""
    name = name.lower()
    return 'placebo' in name and not re.search(r'/|\bor\b', name)


def first_pos(names, text):
    """Position of the first whole-word occurrence of any of names in text, or None."""
    pos = [m.start() for n in names if n
           for m in [re.search(r'(?<![a-z0-9])' + re.escape(n) + r'(?![a-z0-9])', text.lower())] if m]
    return min(pos) if pos else None


def itv_names(itv):
    return {x.lower().strip() for x in [itv.get('name', '')] + itv.get('otherNames', []) if x.strip()}


def arm_role(names, nct):
    """Role of a drug (set of lowercase names) in a ClinicalTrials.gov record.

    Returns drug_arm_role, trial_arm_types, drug_under_test, intervention_flags, matched_names, enrollment.
    """
    path = CTGOV_DIR / f'{nct}.json'
    if not path.exists():
        return 'no_arms', '', np.nan, '', '', np.nan
    prot = json.loads(path.read_text()).get('protocolSection', {})
    design = prot.get('designModule', {})
    enrollment = design.get('enrollmentInfo', {}).get('count', np.nan)
    ident = prot.get('identificationModule', {})
    title = ' ; '.join([ident.get('officialTitle', ''), ident.get('briefTitle', '')])
    module = prot.get('armsInterventionsModule') or {}
    itvs = [i for i in module.get('interventions', []) if not is_placebo(i.get('name', ''))]
    drug_itvs = [i for i in itvs if i.get('type', 'DRUG') in DRUG_TYPES]
    matched = [i for i in itvs if names and has_name(names, ' ; '.join(itv_names(i)))]
    matched_names = '|'.join(sorted(n for n in names if any(has_name({n}, ' ; '.join(itv_names(i)))
                                                            for i in matched)))
    flags = set()
    for i in matched:
        nm = i.get('name', '').lower()
        if 'placebo' in nm:
            flags.add('with_placebo')
        if re.search(r'/|\+|\band\b|,', nm):
            flags.add('combined')
    several_drugs = len(drug_itvs) > 1 or 'combined' in flags
    pk = bool(re.search(PK_WORDS, title.lower())) or (
        prot.get('eligibilityModule', {}).get('healthyVolunteers') is True
        and design.get('phases', []) == ['PHASE1'])
    flags = '|'.join(sorted(flags | ({'pk_or_interaction'} if pk else set())))
    arms = module.get('armGroups', [])
    all_types = '|'.join(sorted({a.get('type') or 'NA' for a in arms}))
    if not matched:
        return ('unknown' if arms else 'no_arms'), all_types, np.nan, flags, matched_names, enrollment
    if not arms:
        role, has_comparator, under = 'no_arm_groups', False, True
    else:
        labels = {lab for i in matched for lab in i.get('armGroupLabels', [])}
        m_names = {i.get('name', '').lower() for i in matched}
        in_arm = [a.get('label') in labels
                  or any(x.split(':', 1)[-1].strip().lower() in m_names for x in a.get('interventionNames', []))
                  for a in arms]
        # EXPERIMENTAL arms labelled as placebo arms are comparators
        types = ['PLACEBO_COMPARATOR' if a.get('type') == 'EXPERIMENTAL' and 'placebo' in a.get('label', '').lower()
                 else a.get('type') or 'NA' for a in arms]
        role = '|'.join(sorted({a.get('type') or 'NA' for a, x in zip(arms, in_arm) if x}))
        if not role:
            return 'unknown', all_types, np.nan, flags, matched_names, enrollment
        comparators = [x for t, x in zip(types, in_arm) if t != 'EXPERIMENTAL']
        has_comparator = bool(comparators)
        if 'EXPERIMENTAL' in types:
            # in an EXPERIMENTAL arm and absent from at least one comparator arm
            exp = any(x for t, x in zip(types, in_arm) if t == 'EXPERIMENTAL')
            under = exp and (not comparators or not all(comparators))
        else:
            under = any(in_arm) and (not all(in_arm) or len(itvs) == 1)
        under = bool(under)
    if under and not has_comparator and several_drugs and first_pos(names, title) is None:
        under = 'review'
    if under is True and pk:
        mine = first_pos(names, title)
        others = [first_pos(itv_names(i), title) for i in drug_itvs if i not in matched]
        if mine is None or any(p is not None and p < mine for p in others):
            under = 'review'
    return role, all_types, under, flags, matched_names, enrollment


def counts_as_negative(tclass, role, under_test):
    if not tclass.startswith('negative_'):
        return False
    if role in ('unknown', 'no_arms'):
        return UNKNOWN_ROLE_POLICY == 'keep_negative'
    return under_test is True


# (drugbank_id, NCT, disease substring, expected values): known roles of single trials
GROUND_TRUTH = [
    # moxifloxacin, positive QT control
    ('DB00218', 'NCT01721135', 'asthma', dict(drug_arm_role='ACTIVE_COMPARATOR', ldddep_label='excluded')),
    ('DB01132', 'NCT00787644', 'asthma', dict(ldddep_label='negative')),  # pioglitazone
    # glyburide, comparator to pioglitazone
    ('DB01016', 'NCT00521820', 'diabetes', dict(drug_arm_role='ACTIVE_COMPARATOR', counts_as_negative=False)),
    ('DB00413', 'NCT01622088', 'amyotrophic', dict(drug_arm_role='unknown')),  # pramipexole vs dexpramipexole
    ('DB00412', 'NCT00203632', 'diabetes', dict(drug_under_test=True, intervention_flags='combined|with_placebo')),
    ('DB00860', 'NCT00430677', 'lupus', dict(drug_under_test=False, counts_as_negative=False)),  # prednisolone
    ('DB00758', 'NCT00385138', 'atherosclerosis', dict(drug_under_test=False, counts_as_negative=False)),  # clopidogrel
]


def check(ldddep, dbid, nct, disease, expected):
    t = ldddep[(ldddep['drugbank_id'] == dbid) & (ldddep['NCT'] == nct)
               & ldddep['ind_name'].str.lower().str.contains(disease)]
    ok = len(t) > 0
    for _, x in t.iterrows():
        got = {k: x[k] for k in expected}
        ok &= all(got[k] == v for k, v in expected.items())
        print(f'  {dbid} {x["repodb_drug_name"]} {nct} {x["ind_name"]}: {got}')
    print(f'  -> {"ok" if ok else "FAILED"} (expected {expected})')
    return ok


def trial_class(reason):
    if reason in NEGATIVE:
        return NEGATIVE[reason]
    return reason if reason in KEEP else 'uninformative'


if __name__ == '__main__':
    # ---- stop reason per text: curated table, then Lorenzo's review on top
    dec = pd.read_csv(WHY_STOPPED_FILE, sep='\t', keep_default_na=False)
    dec['why_stopped'] = norm(dec['why_stopped'])
    assert not dec['why_stopped'].duplicated().any(), 'duplicated texts in the decision table'
    rev = pd.read_csv(REVIEW_FILE, sep='\t', keep_default_na=False)
    rev['why_stopped'] = norm(rev['why_stopped'])
    rev['decision'] = rev['lorenzo'].str.split(r'[\s:(]', regex=True).str[0]
    bad = set(rev['decision']) - set(REVIEW_DECISION)
    assert not bad, f'unknown review decisions: {bad}'
    reason = dict(zip(dec['why_stopped'], dec['stop_reason']))
    review = dict(zip(rev['why_stopped'], rev['decision'].map(REVIEW_DECISION)))
    review_text = dict(zip(rev['why_stopped'], rev['lorenzo']))

    repo = pd.read_csv(REPODB_FILE)
    repodb_name = repo.drop_duplicates('drugbank_id').set_index('drugbank_id')['drug_name'].to_dict()
    repodb_names = repo.dropna(subset=['drug_name']).groupby('drugbank_id')['drug_name'].agg(set).to_dict()
    failed = repo[repo['status'] != 'Approved'].copy()
    failed['why_stopped'] = norm(failed['DetailedStatus'])
    src, rsn = [], []
    for t in failed['why_stopped']:
        if pd.isna(t) or t == '':
            src.append('missing'); rsn.append('missing')
        elif t in review:
            src.append('lorenzo_review'); rsn.append(review[t])
        elif t in reason:
            src.append('curated_table'); rsn.append(reason[t])
        else:
            src.append('not_curated'); rsn.append('not_curated')
    failed['label_source'] = src
    failed['stop_reason'] = rsn
    # category of the curated table before the review, for pair_stop_class (as in the previous version)
    failed['stop_reason_table'] = [reason.get(t, 'missing' if pd.isna(t) or t == '' else 'not_curated')
                                   for t in failed['why_stopped']]
    failed['lorenzo_decision'] = failed['why_stopped'].map(review_text).fillna('')
    failed['trial_class'] = failed['stop_reason'].map(trial_class)
    # one row per NCT: every record of an NCT must carry the same status and text
    per_nct = failed.groupby('NCT').agg(n_status=('status', 'nunique'), n_text=('why_stopped', 'nunique'))
    assert (per_nct[['n_status', 'n_text']] <= 1).all().all(), 'an NCT has records with different status or text'
    trial_info = (failed.drop_duplicates('NCT')
                  .set_index('NCT')[['status', 'phase', 'why_stopped', 'stop_reason', 'label_source',
                                     'lorenzo_decision', 'trial_class', 'stop_reason_table']])

    # ---- pairs of 04_
    pairs = pd.read_csv(OUT_DIR / 'repodb_signature_lincs_pairs.tsv', sep='\t')
    pairs['psamples'] = pairs[['dsa_biggest_ctrl_case', 'creeds_biggest_ctrl_case']].map(smaller_arm).max(axis=1)
    rows, per_pair = [], []
    for _, r in pairs.iterrows():
        ncts = [] if pd.isna(r['failed_trials']) else str(r['failed_trials']).split('|')
        info = trial_info.reindex(ncts)
        info['stop_reason'] = info['stop_reason'].fillna('not_curated')
        info['trial_class'] = info['trial_class'].fillna('not_curated')
        info['stop_reason_table'] = info['stop_reason_table'].fillna('not_curated')
        lincs = [] if pd.isna(r['lincs_pert_inames']) else str(r['lincs_pert_inames']).split('|')
        names = name_variants(repodb_names.get(r['drugbank_id'], set()) | set(lincs))
        roles = pd.DataFrame([arm_role(names, nct) for nct in ncts], index=info.index,
                             columns=['drug_arm_role', 'trial_arm_types', 'drug_under_test',
                                      'intervention_flags', 'matched_names', 'enrollment'])
        info = pd.concat([info, roles], axis=1)
        info['counts_as_negative'] = [counts_as_negative(c, ro, u) for c, ro, u in
                                      zip(info['trial_class'], info['drug_arm_role'], info['drug_under_test'])]
        for nct, t in info.iterrows():
            rows.append({'drugbank_id': r['drugbank_id'], 'ind_id': r['ind_id'], 'NCT': nct,
                         **t.drop('stop_reason_table').to_dict()})
        if r['label'] == 'approved' or not ncts:
            lab = {'approved': 'positive', 'conflict': 'conflict'}.get(r['label'], 'excluded')
            per_pair.append({'n_failed_trials': len(ncts), 'trial_stop_reasons': '', 'pair_stop_class': '',
                             'clinical_stop_enrolled': '', 'all_withdrawn': '',
                             'ldddep_label': lab, 'ldddep_negative_reasons': '', 'ldddep_label_any_arm': lab})
            continue
        reasons = info['stop_reason_table'].tolist()
        enrolled = info.loc[info['status'].isin(['Terminated', 'Suspended']), 'stop_reason_table'].tolist()
        negs_any = sorted({c for c in info['trial_class'] if c.startswith('negative_')})
        negs = sorted(set(info.loc[info['counts_as_negative'], 'trial_class']))
        lab = 'conflict' if r['label'] == 'conflict' else ('negative' if negs else 'excluded')
        lab_any = 'conflict' if r['label'] == 'conflict' else ('negative' if negs_any else 'excluded')
        per_pair.append({'n_failed_trials': len(ncts), 'trial_stop_reasons': '|'.join(reasons),
                         'pair_stop_class': pair_class(reasons),
                         'clinical_stop_enrolled': pair_class(enrolled) if enrolled else 'none_enrolled',
                         'all_withdrawn': bool((info['status'] == 'Withdrawn').all()),
                         'ldddep_label': lab, 'ldddep_negative_reasons': '|'.join(negs),
                         'ldddep_label_any_arm': lab_any})
    out = pd.concat([pairs, pd.DataFrame(per_pair, index=pairs.index)], axis=1)
    by_trial = pd.DataFrame(rows, columns=['drugbank_id', 'ind_id'] + TRIAL_COLS)

    # ---- the L-DDDEP dataset: pair x trial, approved pairs with empty trial columns
    ldddep = out[PAIR_COLS].merge(by_trial, on=['drugbank_id', 'ind_id'], how='left')
    ldddep = ldddep.sort_values(['ind_name', 'ldddep_label', 'drug_name', 'NCT'], na_position='last')

    # ---- summary per Psamples threshold
    summ = []
    for th in THRESHOLDS:
        q = out[out['psamples'] >= th]
        lab = q[q['ldddep_label'].isin(['positive', 'negative'])]
        per_dis = lab.pivot_table(index='ind_id', columns='ldddep_label', values='drugbank_id',
                                  aggfunc='nunique', fill_value=0).reindex(columns=['positive', 'negative'], fill_value=0)
        summ.append({'min_psamples': th, **q['ldddep_label'].value_counts().to_dict(),
                     'diseases': q['ind_id'].nunique(),
                     'diseases_with_negative': int((per_dis['negative'] > 0).sum()),
                     'diseases_with_both': int(((per_dis['positive'] > 0) & (per_dis['negative'] > 0)).sum()),
                     'diseases_with_ge5_each': int(((per_dis['positive'] >= 5) & (per_dis['negative'] >= 5)).sum()),
                     'drugs_labelled': lab['drugbank_id'].nunique()})
    summ = pd.DataFrame(summ)

    # ---- write
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ldddep.to_csv(OUT_DIR / 'ldddep_pairs_by_trial.tsv', sep='\t', index=False)
    summ.to_csv(OUT_DIR / 'ldddep_summary.tsv', sep='\t', index=False)
    old_trial = out[['drugbank_id', 'drug_name', 'ind_id', 'ind_name', 'label']].merge(by_trial, on=['drugbank_id', 'ind_id'])
    old_trial = old_trial[old_trial['label'] != 'approved']
    old_trial.to_csv(OUT_DIR / 'repodb_stop_reason_by_trial.tsv', sep='\t', index=False)
    out.to_csv(OUT_DIR / 'repodb_signature_lincs_pairs_stop_reason.tsv', sep='\t', index=False)

    na = out[(out['label'] == 'not_approved') & (out['max_psamples'] >= PSAMPLES)]
    summary = pd.concat([
        na['pair_stop_class'].value_counts().rename_axis('class').reset_index(name='n_pairs').assign(view='pair_stop_class'),
        na['clinical_stop_enrolled'].value_counts().rename_axis('class').reset_index(name='n_pairs').assign(view='clinical_stop_enrolled'),
        pd.DataFrame([{'view': 'all_withdrawn', 'class': 'True', 'n_pairs': int((na['all_withdrawn'] == True).sum())}]),
        na['ldddep_label'].value_counts().rename_axis('class').reset_index(name='n_pairs').assign(view='ldddep_label'),
    ])[['view', 'class', 'n_pairs']]
    summary.to_csv(OUT_DIR / f'repodb_stop_reason_summary_ge{PSAMPLES}Psamples.tsv', sep='\t', index=False)
    print(f'not-approved pairs at >= {PSAMPLES} Psamples: {len(na)}')
    print(summary.to_string(index=False))
    print('\nL-DDDEP labels by Psamples threshold:')
    print(summ.to_string(index=False))
    print('\nlabel source of the trials of not-approved pairs at >= 5 Psamples:')
    q5 = ldddep[(ldddep['label'] == 'not_approved') & (ldddep['psamples'] >= 5)].drop_duplicates('NCT')
    print(q5['label_source'].value_counts().to_string())

    # ---- arm role: negative trials not counted, and unknown / no_arms roles
    show = ['repodb_drug_name', 'ind_name', 'psamples', 'NCT', 'drug_arm_role', 'drug_under_test',
            'intervention_flags', 'trial_class']
    ldddep['repodb_drug_name'] = ldddep['drugbank_id'].map(repodb_name)
    review = ldddep[(ldddep['ldddep_label_any_arm'] == 'negative') & (ldddep['ldddep_label'] != 'negative')]
    review = review[review['trial_class'].str.startswith('negative_', na=False)]
    review.drop(columns='repodb_drug_name').to_csv(OUT_DIR / 'ldddep_negative_to_nonnegative_review.tsv',
                                                   sep='\t', index=False)
    print(f'\nUNKNOWN_ROLE_POLICY = {UNKNOWN_ROLE_POLICY}')
    print(f'pairs negative -> non-negative: {review[["drugbank_id", "ind_id"]].drop_duplicates().shape[0]}')
    print(review[show].to_string(index=False))
    neg_trials = ldddep[ldddep['trial_class'].str.startswith('negative_', na=False)]
    unk = neg_trials[neg_trials['drug_arm_role'].isin(['unknown', 'no_arms'])]
    rev_t = neg_trials[neg_trials['drug_under_test'].astype(str) == 'review']
    rev_t.drop(columns='repodb_drug_name').to_csv(OUT_DIR / 'ldddep_under_test_review.tsv', sep='\t', index=False)
    for th in [5, 10]:
        u = rev_t[rev_t['psamples'] >= th]
        print(f'negative_* trials with drug_under_test = review at >= {th} Psamples: '
              f'{u[["drugbank_id", "ind_id"]].drop_duplicates().shape[0]} pairs, {u["NCT"].nunique()} trials')
    print(rev_t[show].to_string(index=False))
    for th in [5, 10]:
        u = unk[unk['psamples'] >= th]
        print(f'negative_* trials with role unknown/no_arms at >= {th} Psamples: '
              f'{u[["drugbank_id", "ind_id"]].drop_duplicates().shape[0]} pairs, {u["NCT"].nunique()} trials')
    print(unk[show].to_string(index=False))

    print('\nground-truth checks:')
    assert all(check(ldddep, *c) for c in GROUND_TRUTH), 'ground-truth check failed'
    print('  passed')
