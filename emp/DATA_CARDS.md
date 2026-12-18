# Data cards

One card per data set in the empirical study (the empirical protocol). Counts are those printed by `emp/02_prep_<name>.R` after the stated exclusions. ‘Events’ in the EPV is the smaller outcome class for logistic models and the number of events for Cox models. None of the derived row-level data are tracked in git; every file is rebuilt from the source by the scripts.

## gusto
- Source / citation: GUSTO-I trial, as shipped in the R package `predtools` (version 0.0.3, data set `gusto`, https://github.com/resplab/predtools). GUSTO Investigators, N Engl J Med 1993; the prediction model is Lee et al., Circulation 1995. Steyerberg (2019) uses the same data throughout his book.
- Licence / terms: `predtools` is distributed under GPL, data included (checked 2026-11-09 from the package DESCRIPTION). Redistribution: yes, under GPL. The package help gives the source only as ‘Internet’. We use the copy in the package and redistribute nothing.
- Population and setting: patients with acute myocardial infarction treated with thrombolysis in the GUSTO-I trial, 1990–1993, many countries.
- Unit: patient.
- Outcome: death within 30 days (`day30`). 2851 events in 40 830 patients (7.0%).
- Model: logistic; Part A.
- Predictors (candidate df 8): Steyerberg’s eight binary predictors of Table 13.3. Shock (`sho`, Killip III–IV), age > 65, high risk (`hig`, anterior infarct or previous MI), diabetes, hypotension (`hyp`, systolic BP < 100), tachycardia (`hrt`, pulse > 80), time to relief > 1 h (`ttr`), female sex. All are available at presentation.
- Missingness: none in these predictors.
- Split unit: region (`regl`), 16 levels with 1231–4352 patients and 95–294 deaths. Regions 10 and 16 have fewer than 100 deaths and are never held out.
- Known issues:
  - The `predtools` help page describes `hrt` as hormone replacement therapy. In the data it equals pulse > 80 in 99.98% of patients, Steyerberg’s tachycardia.
  - The prep script checks the coding of `hyp`, `hrt`, `hig` and `sho` against the source variables and prints the agreement.

## ist
- Source / citation: International Stroke Trial database, version 2 (corrected), Edinburgh DataShare, https://datashare.ed.ac.uk/handle/10283/124. Sandercock et al., Trials 2011;12:101. Downloaded 2026-11-09; URL and md5 in `emp/data/raw/ist/SOURCE.txt`.
- Licence / terms: Open Data Commons Attribution License (ODC-By), from the DataShare end-user licence (checked 2026-11-09). Redistribution: yes, with attribution and the licence notice. We redistribute no rows. A paper that uses the data states: ‘Contains information from the International Stroke Trial database, which is made available under the ODC Attribution License.’
- Population and setting: patients with suspected acute ischaemic stroke randomised within 48 hours to aspirin and/or subcutaneous heparin, 1991–1996, 36 countries.
- Unit: patient.
- Outcome: dead or dependent at six months (`OCCODE` 1–2 against 3–4). 11 535 events in 18 304 patients (63.0%). The smaller class (6769 independent survivors) sets the EPV.
- Model: logistic; Part A.
- Predictors (candidate df 24), all recorded at randomisation:
  - age, male sex, systolic blood pressure, delay from stroke onset;
  - conscious state (drowsy, unconscious; reference fully alert);
  - symptoms on waking, atrial fibrillation, CT done, infarct visible on CT;
  - heparin in the past 24 h, aspirin in the past 3 days;
  - the eight deficit items (yes against no or ‘cannot assess’);
  - stroke subtype (TACS, PACS, POCS, other; reference LACS).

  Allocated trial treatment is excluded.
- Missingness:
  - Six-month outcome unknown for 150 patients (excluded).
  - Atrial fibrillation and prior aspirin not coded for 981 pilot-phase patients.
  - Prior heparin missing for 342.

  Complete cases are used. This removes the pilot phase.
- Split unit: country (36). Fifteen countries have at least 100 events and 100 non-events and are held out in turn.
- Known issues: the file is Latin-1 encoded. ‘Cannot assess’ deficits occur mainly in unconscious patients, so they are coded as ‘no’ and the conscious state carries that information.

## uci_heart
- Source / citation: Janosi, Steinbrunn, Pfisterer and Detrano (1989), Heart Disease [Dataset], UCI Machine Learning Repository, https://doi.org/10.24432/C52P4X. Detrano et al., Am J Cardiol 1989. Downloaded 2026-11-09; URL and md5 in `emp/data/raw/uci_heart/SOURCE.txt`.
- Licence / terms: Creative Commons Attribution 4.0 International (CC BY 4.0), stated on the UCI page (checked 2026-11-09). Redistribution: yes, with attribution. We redistribute no rows.
- Population and setting: patients referred for coronary angiography at four centres: the Cleveland Clinic, the Hungarian Institute of Cardiology (Budapest), University Hospitals Zürich and Basel, and the VA Medical Center (Long Beach), 1980s.
- Unit: patient.
- Outcome: angiographic coronary disease (`num` > 0). 391 events in 766 complete cases (51.0%).
- Model: logistic; Part A.
- Predictors (candidate df 12): age, male sex, chest pain type (typical angina, atypical angina, non-anginal; reference asymptomatic), resting systolic blood pressure, fasting glucose > 120 mg/dl, resting ECG (ST-T abnormality, left ventricular hypertrophy; reference normal), maximum heart rate, exercise-induced angina and ST depression.
  - These come from a non-invasive work-up, not all at one visit. They are available before angiography, the decision the model serves.
- Missingness:
  - Cholesterol is coded 0 for every Swiss patient and many VA patients, so it is left out.
  - Slope, number of vessels (`ca`) and thallium (`thal`) are mostly missing outside Cleveland, so they are left out too.
  - Among the rest, fasting glucose is missing for 90 patients and blood pressure for 60 (one value of 0 set to missing), with a few more for the exercise variables.
  - Complete cases leave 46 of the 123 Swiss patients.
- Split unit: centre (Cleveland 303, Hungary 284, Switzerland 46, VA 133). Only Cleveland and Hungary have 100 or more patients in each outcome class and are held out.
  - With a pool of fewer than 500 patients, only EPV 5 is feasible under the half-pool rule (the empirical protocol).
- Known issues: the event rate differs sharply between centres (Switzerland 98%, VA 78%, Cleveland 46%, Hungary 36%). External calibration in the large will therefore be poor for every method; the slope is the readout that compares methods.

## rotterdam_gbsg
- Source / citation:
  - Development cohort: Rotterdam tumour bank (`survival::rotterdam`), Foekens et al., Cancer Res 2000.
  - External cohort: German Breast Cancer Study Group trial (`survival::gbsg`), Schumacher et al., J Clin Oncol 1994.
  - Royston and Altman, BMC Med Res Methodol 2013, used the pair for external validation.
  - Both come from R package `survival` 3.8.6.
- Licence / terms: the `survival` package is LGPL (≥ 2), data included (checked 2026-11-09). Redistribution: yes. We redistribute no rows.
- Population and setting: women with primary breast cancer. Rotterdam, 1978–1993, 2982 patients. GBSG, node-positive patients in a trial, 1984–1989, 686 patients.
- Unit: patient.
- Outcome: recurrence-free survival (recurrence or death, whichever comes first), as defined in the `survival` vignette on validating a Cox model, censored at 5 years. 1560 events in 3668 patients (Rotterdam 1275, GBSG 285).
- Model: Cox (piecewise-exponential full likelihood); Part A.
- Predictors (candidate df 9): age, menopausal status, tumour size (20–50 mm, > 50 mm; reference ≤ 20 mm), grade 3 (against 1–2), log(1 + positive nodes), log(1 + progesterone receptor), log(1 + oestrogen receptor) and hormonal therapy.
  - GBSG size in millimetres is cut at Rotterdam’s categories.
  - Chemotherapy is not recorded in GBSG, so it is left out.
- Missingness: none.
- Split unit: cohort. Both cohorts are held out in turn. With GBSG as the only pool, EPV 20 is not feasible under the half-pool rule.
- Known issues:
  - Case mix differs by design: GBSG is node-positive only, while 48% of Rotterdam patients are node-negative.
  - GBSG has grade 1 tumours, which are pooled with grade 2.

## nwtco
- Source / citation: National Wilms Tumor Study, NWTS-3 and NWTS-4 (`survival::nwtco`). Breslow and Chatterjee, Appl Stat 1999; Green et al., J Clin Oncol 1998.
- Licence / terms: as for `rotterdam_gbsg`, the `survival` package (LGPL ≥ 2). Redistribution: yes. We redistribute no rows.
- Population and setting: children with Wilms tumour in two consecutive North American trials. NWTS-3 (1979–1986) has 1857 patients and NWTS-4 (1986–1994) has 2171.
- Unit: patient.
- Outcome: relapse, censored at 5 years. 565 events in 4028 patients (14.0%).
- Model: Cox; Part A.
- Predictors (candidate df 5): unfavourable histology by central pathology review, stage (II, III, IV; reference I) and age in years. All are available at diagnosis. Central histology may come some days later than the local reading.
- Missingness: none.
- Split unit: study (NWTS-3, NWTS-4), a temporal split. Both are held out in turn.
- Known issues: age is stored in months in the package and converted to years.

## trialbench
- Source / citation: TrialBench, mortality-event prediction task. Chen, Fu et al., ‘TrialBench: multi-modal AI-ready datasets for clinical trial prediction’, Sci Data 2025 (arXiv 2407.00631). Zenodo record 15455785 (DOI 10.5281/zenodo.15455785), file `mortality-event-prediction.zip`, md5 f0a9bad80d5abf5b6b8c42d0c7512c4e. Downloaded 2026-11-10; URL and md5 in `emp/data/raw/trialbench/SOURCE.txt`.
- Licence / terms:
  - The Zenodo record states CC BY 4.0 (checked 2026-11-10). The project page (huyjj.github.io/Trialbench) states no licence.
  - The paper adds terms for its sources: ClinicalTrials.gov data are ‘generally free for use’, DrugBank data are free for academic and non-profit research and education, and the TrialTrove subset is for non-commercial use only.
  - We use only fields that come from the ClinicalTrials.gov registry records, not the DrugBank-derived SMILES. Redistribution: we redistribute no rows, raw or derived.
- Population and setting: interventional trials of phase 1–4 registered on ClinicalTrials.gov with posted results that report mortality, as curated by TrialBench.
- Unit: **trial**, not patient. The model predicts whether a trial will report any death, from its registered design. It is a trial-level prediction model and is presented as such, not as a patient-level clinical prediction model.
- Outcome: any death reported in the trial’s results (TrialBench’s `Y/N`, mortality rate > 0). 7020 events in 17 916 trials (39.2%). The paper’s Table 3 gives 31.3K trials for this task, the same row as the serious-adverse-event task. The files contain 17 916 (phase 1: 2014, phase 2: 8116, phase 3: 4840, phase 4: 2946), so the table row appears to have been copied.
- Model: logistic; Part A.
- Predictors (candidate df 26), all from structured registry fields:
  - phase (2, 3, 4; reference 1);
  - log enrollment and log number of arms;
  - randomised allocation, masking level (0–4), placebo arm;
  - primary purpose (treatment, prevention; reference other);
  - intervention types (drug, biological, device, procedure, behavioural, radiation);
  - healthy volunteers accepted, minimum age in years, no upper age limit or one of 65 or more;
  - data monitoring committee, industry lead sponsor;
  - ICD-10 chapter of the condition codes (malignant neoplasm C, circulatory I, infectious A–B, respiratory J) and ICD codes missing.

  Free text (summary, eligibility criteria, intervention descriptions), MeSH terms and SMILES are not used.
  - **Exception to ‘available at prediction time’:** for trials with posted results, the registry’s enrollment is the actual enrollment, not the planned one. It is used as a stand-in for the planned size, which the files do not contain. It is the strongest predictor, so the apparent performance of every method is somewhat optimistic for a model used before the trial starts. This affects all methods alike.
- Missingness: none after coding. A missing allocation (mostly single-group trials) counts as not randomised, missing masking as none, missing arms as one, missing minimum age as 0, missing maximum age as no limit, and missing DMC or sponsor information as ‘no’. ICD codes are missing for 2554 trials, flagged by their own column.
- Split unit: registration period, from the NCT number, which ClinicalTrials.gov assigns in order of registration. NCT00 (roughly 1999–2009), NCT01 (about 2009–2013), NCT02 (about 2013–2016), NCT03 (about 2016–2019) and NCT04 (about 2019–2021) each have at least 100 events and non-events and are held out in turn. NCT05 and NCT06 (214 trials, 38 events) are pooled and never held out. The year ranges are approximate.
  - TrialBench’s own random 80/20 split is not used. The paper does not recommend a temporal split, but it encourages users to make ‘their own reasonable splits’. A period split fits Steyerberg’s design and tests transport over time.
- Known issues:
  - The event rate falls over time (48% in NCT00, 31% in NCT04). External calibration in the large will therefore differ by period for every method; the slope is the readout that compares methods.
  - Trials enter only if they posted results with mortality information, which selects completed, often larger and industry-sponsored trials.
