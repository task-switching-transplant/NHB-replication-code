* prep1.do
*
* Purpose: Data preparation pipeline
*          - Construct surgery sequence
*          - Calculate risk scores
*          - Add surgeon/center factors
*          - Construct IV
*
* Output: surgery_master.dta, analysis_master.dta

clear all
set more off
set seed 6789

cd "$DATA"

* 1. Prepare donor clamp datetime
use donor_clamp_time.dta, clear

* Convert daily date to datetime (milliseconds since 1960-01-01)
gen double clamp_datetime = don_clamp_dt * 24*60*60*1000 + don_clamp_tm
format clamp_datetime %tc

save donor_clamp_clean.dta, replace


* 2. Merge candidate and transplant data

*--- 2a. Kidney/Kidney-Pancreas/Pancreas block ---
use cand_kipa, clear
egen tag = tag(px_id)
keep if tag
drop tag

* Merge cold ischemia times by organ
merge 1:1 px_id using tx_ki, keepusing(rec_cold_isch_tm) nogen
rename rec_cold_isch_tm cit_ki

merge 1:1 px_id using tx_kp, keepusing(rec_cold_isch_tm) nogen
rename rec_cold_isch_tm cit_kp

merge 1:1 px_id using tx_pa, keepusing(rec_pa_preserv_tm) nogen
rename rec_pa_preserv_tm cit_pa

* Coalesce ischemia time by organ type
gen double cold_ischemia_hours = .
replace cold_ischemia_hours = cit_ki if wl_org=="KI"
replace cold_ischemia_hours = cit_kp if wl_org=="KP"
replace cold_ischemia_hours = cit_pa if wl_org=="PA"
drop cit_ki cit_kp cit_pa

tempfile kipa_data
save `kipa_data'


*--- 2b. Liver/Intestine block ---
use cand_liin, clear

merge 1:1 px_id using tx_li, keepusing(rec_cold_isch_tm)
drop if _merge==2
drop _merge

merge 1:1 px_id using tx_in, keepusing(rec_tot_isch)
drop if _merge==2
drop _merge

* Use total ischemic time for intestine
gen double cold_ischemia_hours = rec_cold_isch_tm
replace cold_ischemia_hours = rec_tot_isch if wl_org=="IN"
drop rec_cold_isch_tm rec_tot_isch

* Append kidney/pancreas data
append using `kipa_data'

* Remove duplicates
egen tag = tag(px_id)
drop if tag==0
drop tag

* Winsorize cold ischemia time at 99th percentile by organ type
foreach org in "KI" "KP" "PA" "LI" "IN" {
    sum cold_ischemia_hours if wl_org=="`org'", detail
    replace cold_ischemia_hours = r(p99) if wl_org=="`org'" & cold_ischemia_hours > r(p99) & cold_ischemia_hours != .
}


* 3. Merge surgeon and donor information

*--- Surgeon NPI ---
merge 1:1 px_id using SurgNPI
drop if _merge==2
drop _merge

*--- Create organ type variable ---
gen organ = .
replace organ = 1 if wl_org=="KI"
replace organ = 2 if wl_org=="LI"
replace organ = 3 if wl_org=="KP"
replace organ = 4 if wl_org=="PA"
replace organ = 5 if wl_org=="IN"
label define organ_lbl 1 "Kidney" 2 "Liver" 3 "Kidney-Pancreas" 4 "Pancreas" 5 "Intestine"
label values organ organ_lbl

*--- Sample restrictions ---
drop if rec_tx_dt == .
drop if surg_npi == .
gen year = year(rec_tx_dt)
keep if inrange(year, 2007, 2019)

*--- Donor characteristics ---
merge m:1 donor_id using DonLiveDeceased, ///
    keepusing(don_age don_male don_race_black don_race_hispanic don_race_asian ///
              don_bmi don_hypert don_diab don_hcv don_bld_A don_bld_B don_bld_O ///
              don_cod_anoxia don_cod_cva don_cod_headtrauma don_dcd KDPI don_ty)
drop if _merge==2
drop _merge

* Living donor flag
gen byte living = (don_ty=="L")
label var living "Living donor (vs deceased)"

*--- Clamp datetime ---
merge m:1 donor_id using donor_clamp_clean.dta
drop if _merge==2
drop _merge


* 4. Construct candidate covariates

* Demographics
gen can_male = (can_gender=="M")
gen can_race_hispanic = (can_race==2000)
gen can_race_black = (can_race==16)
gen can_race_asian = (can_race==64)

* Blood type
gen can_bld_A  = inlist(can_abo,"A","A1","A2")
gen can_bld_B  = (can_abo=="B")
gen can_bld_AB = inlist(can_abo,"AB","A1B","A2B")
gen can_bld_O  = (can_abo=="O")

* Education
gen can_edu_college = inlist(can_education, 5, 6)

* Insurance
gen can_pay_private  = (can_primary_pay==1)
gen can_pay_medicaid = (can_primary_pay==2)
gen can_pay_medicare = inlist(can_primary_pay, 3, 4, 13)

* Previous transplant
gen can_prev_tx = (can_prev_tx==1) if can_prev_tx!=.

* Health conditions (diabetes, hypertension)
cap confirm variable can_diab
if !_rc {
    gen byte can_diabetes = inlist(can_diab, 2, 3, 4)
    label var can_diabetes "Candidate has diabetes"
}
cap confirm variable can_htn
if !_rc {
    gen byte can_hypert = (can_htn == 1)
    label var can_hypert "Candidate has hypertension"
}


* 5. Risk scores

*--- Dialysis Duration (for kidney patients) ---
capture confirm variable can_dial_dt
if !_rc {
    gen dialdur = (rec_tx_dt - can_dial_dt) / 365 if can_dial_dt != .
    replace dialdur = 0 if dialdur < 0 | dialdur == .
    replace dialdur = 12 if dialdur > 12 & dialdur != .
    label var dialdur "Years on dialysis (capped at 12)"
}
else {
    gen dialdur = .
}

*--- EPTS Score (for kidney candidates) ---
* Ref: https://optn.transplant.hrsa.gov/media/1511/guide_to_calculating_interpreting_epts.pdf
capture confirm file "CanCleanData.dta"
if !_rc {
    merge m:1 px_id using CanCleanData.dta, keepusing(EPTS) nogen keep(1 3)
}

capture confirm variable EPTS
if _rc {
    gen EPTS = .
}

* Calculate raw EPTS for kidney patients where missing
gen byte _calc_epts = (inlist(organ, 1, 3) & EPTS == .)
gen _age25 = max(can_age_at_listing - 25, 0) if _calc_epts
gen _diab = inlist(can_diab, 2, 3, 4) if _calc_epts
gen _prevtx = (can_prev_tx == 1) if _calc_epts
replace _prevtx = 0 if _prevtx == . & _calc_epts

gen double _epts_raw = 0.047 * _age25 - 0.015 * _diab * _age25 ///
    + 0.398 * _prevtx - 0.237 * _diab * _prevtx ///
    + 0.315 * ln(dialdur + 1) - 0.099 * _diab * ln(dialdur + 1) ///
    + 0.130 * (dialdur == 0) - 0.348 * _diab * (dialdur == 0) ///
    + 1.262 * _diab if _calc_epts

xtile _epts_pctl = _epts_raw if _calc_epts, nq(100)
replace EPTS = _epts_pctl / 100 if _calc_epts & EPTS == .
drop _calc_epts _age25 _diab _prevtx _epts_raw _epts_pctl
label var EPTS "EPTS score (0-1 percentile)"

*--- MELD Score (for liver candidates) ---
capture confirm variable can_last_srtr_lab_meld
if !_rc {
    gen MELD = can_last_srtr_lab_meld
    label var MELD "MELD score at transplant"
}
else {
    capture confirm file "cand_liin.dta"
    if !_rc {
        merge m:1 px_id using cand_liin.dta, keepusing(can_last_srtr_lab_meld) nogen keep(1 3)
        gen MELD = can_last_srtr_lab_meld
        label var MELD "MELD score at transplant"
    }
    else {
        gen MELD = .
    }
}

*--- LDRI (Liver Donor Risk Index) - Feng et al., 2006 ---
gen double LDRI = . if inlist(organ, 2, 5)

capture confirm file "donor_disposition_LI.dta"
if !_rc {
    preserve

    merge m:1 donor_id px_id using donor_disposition_LI.dta, ///
        keepusing(don_org don_org_shared) nogen keep(1 3)

    gen byte _don_race_other = (don_race_white == 0 & don_race_black == 0) if !missing(don_race_black)
    gen byte _don_cod_other = (don_cod_anoxia == 0 & don_cod_cva == 0 & don_cod_headtrauma == 0)
    gen byte _li_split = inlist(don_org, "LIS1", "LIS2")

    gen double _ldri_lp = 0 if inlist(organ, 2, 5)

    replace _ldri_lp = _ldri_lp + 0.154 if inrange(don_age, 40, 49) & inlist(organ, 2, 5)
    replace _ldri_lp = _ldri_lp + 0.274 if inrange(don_age, 50, 59) & inlist(organ, 2, 5)
    replace _ldri_lp = _ldri_lp + 0.424 if inrange(don_age, 60, 69) & inlist(organ, 2, 5)
    replace _ldri_lp = _ldri_lp + 0.501 if don_age >= 70 & inlist(organ, 2, 5)

    replace _ldri_lp = _ldri_lp + 0.079 if don_cod_anoxia == 1 & inlist(organ, 2, 5)
    replace _ldri_lp = _ldri_lp + 0.145 if don_cod_cva == 1 & inlist(organ, 2, 5)
    replace _ldri_lp = _ldri_lp + 0.184 if _don_cod_other == 1 & inlist(organ, 2, 5)

    replace _ldri_lp = _ldri_lp + 0.176 if don_race_black == 1 & inlist(organ, 2, 5)
    replace _ldri_lp = _ldri_lp + 0.126 if _don_race_other == 1 & inlist(organ, 2, 5)

    replace _ldri_lp = _ldri_lp + 0.411 if don_dcd == 1 & inlist(organ, 2, 5)
    replace _ldri_lp = _ldri_lp + 0.422 if _li_split == 1 & inlist(organ, 2, 5)

    replace _ldri_lp = _ldri_lp + 0.105 if don_org_shared == 1 & inlist(organ, 2, 5)

    replace _ldri_lp = _ldri_lp + 0.010 * (cold_ischemia_hours - 8) ///
        if !missing(cold_ischemia_hours) & inlist(organ, 2, 5)

    capture confirm variable don_hgt_cm
    if !_rc {
        replace _ldri_lp = _ldri_lp + 0.066 * (170 - don_hgt_cm) / 10 ///
            if !missing(don_hgt_cm) & inlist(organ, 2, 5)
    }

    replace LDRI = exp(_ldri_lp) if inlist(organ, 2, 5)

    xtile _ldri_pctl = LDRI if inlist(organ, 2, 5), nq(100)
    replace LDRI = _ldri_pctl / 100 if inlist(organ, 2, 5)

    drop _don_race_other _don_cod_other _li_split _ldri_lp _ldri_pctl

    restore
}
label var LDRI "LDRI score (0-1 percentile, liver only)"

*--- KDPI (verify 0-1 scale) ---
capture confirm variable KDPI
if !_rc {
    sum KDPI, meanonly
    if r(max) > 1 {
        replace KDPI = KDPI / 100 if KDPI > 1
    }
    label var KDPI "KDPI score (0-1 percentile, kidney only)"
}
else {
    gen KDPI = .
    label var KDPI "KDPI score (0-1 percentile, kidney only)"
}


* 6. Construct outcomes

gen can_days_die = min(pers_optn_death_dt, pers_ssa_death_dt) - rec_tx_dt
replace can_days_die = . if can_days_die < 0

gen byte can_6mo_die = (can_days_die <= 182)
gen byte can_1yr_die = (can_days_die <= 365)
gen byte can_2yr_die = (can_days_die <= 730)
gen byte can_3yr_die = (can_days_die <= 1095)

label var can_6mo_die "6-month post-transplant mortality"
label var can_1yr_die "1-year post-transplant mortality"
label var can_2yr_die "2-year post-transplant mortality"
label var can_3yr_die "3-year post-transplant mortality"

capture confirm file "tx_graftsurv.dta"
if !_rc {
    merge m:1 px_id using tx_graftsurv.dta, keepusing(graftsurv_1y_uncens) nogen keep(1 3)
    gen byte can_1yr_graftfail = (graftsurv_1y_uncens == 0) if graftsurv_1y_uncens != .
    label var can_1yr_graftfail "1-year graft failure (including death)"
    drop graftsurv_1y_uncens
}


* 7. Surgery time and within-day sequence

gen tx_date = rec_tx_dt
bys surg_npi tx_date: gen daily_volume = _N

recast double cold_ischemia_hours
gen double surgery_datetime = clamp_datetime + cold_ischemia_hours*60*60*1000
format surgery_datetime %tc

* Count deceased/living per surgeon-day
bys surg_npi tx_date: egen n_deceased = total(don_ty=="C")
bys surg_npi tx_date: egen n_living   = total(don_ty=="L")

* Hour of surgery for deceased donors
gen byte surgery_hour = hh(surgery_datetime) if don_ty=="C"

* Rank deceased by actual time
bys surg_npi tx_date (surgery_datetime): gen pos_deceased = sum(don_ty=="C") if don_ty=="C"

* Stable rank for living
bys surg_npi tx_date (px_id): gen seq_living = sum(don_ty=="L") if don_ty=="L"

* Business hours cutoffs
local early_hr = 8
local late_hr  = 17

bys surg_npi tx_date: egen n_early = total(surgery_hour < `early_hr')
bys surg_npi tx_date: egen n_late  = total(surgery_hour >= `late_hr')

* Determine insertion point for living donor block
gen int insert_pos = .
replace insert_pos = n_early + 1              if n_deceased>=1 & n_early>0 & n_late>0
replace insert_pos = 1                        if n_deceased>=1 & n_early==0 & n_late>0
replace insert_pos = n_deceased + 1           if n_deceased>=1 & n_early>0 & n_late==0
replace insert_pos = 1 + floor(n_deceased/2)  if n_deceased>=1 & n_early==0 & n_late==0

* Final within-day sequence
gen int intraday_sequence = .
replace intraday_sequence = seq_living if n_deceased==0 & don_ty=="L"
replace intraday_sequence = pos_deceased if n_deceased>=1 & don_ty=="C" & pos_deceased < insert_pos
replace intraday_sequence = pos_deceased + n_living if n_deceased>=1 & don_ty=="C" & pos_deceased >= insert_pos
replace intraday_sequence = insert_pos - 1 + seq_living if n_deceased>=1 & don_ty=="L"

bys surg_npi tx_date (intraday_sequence): assert intraday_sequence == _n

label var intraday_sequence "Within-day surgery sequence (1=first)"

gen byte intraday_seq = intraday_sequence
replace intraday_seq = 3 if intraday_seq > 3
label define seq_lbl 1 "1st" 2 "2nd" 3 "3rd+", replace
label values intraday_seq seq_lbl
label var intraday_seq "Within-day sequence (capped at 3+)"


* 8. Switching variables

sort surg_npi tx_date intraday_sequence

bys surg_npi (tx_date intraday_sequence): gen time_lag = tx_date - tx_date[_n-1]
label var time_lag "Days since previous surgery"

bys surg_npi (tx_date intraday_sequence): gen byte switch_raw = (wl_org != wl_org[_n-1])
replace switch_raw = . if time_lag == .

gen byte switch = switch_raw
replace switch = 0 if time_lag > 7
label var switch "Task switch (7-day reset)"

gen byte switch_14d = switch_raw
replace switch_14d = 0 if time_lag > 14
label var switch_14d "Task switch (14-day reset)"

gen time_lag_cat = time_lag
replace time_lag_cat = 3 if time_lag >= 3 & time_lag != .
label define lag_lbl 0 "Same day" 1 "1 day" 2 "2 days" 3 "3+ days"
label values time_lag_cat lag_lbl

drop n_early n_late insert_pos pos_deceased seq_living

cap drop surgery_hour
gen byte surgery_hour = hh(surgery_datetime)
label var surgery_hour "Hour of surgery (0-23)"


* 9. Surgeon caseload

bys surg_npi organ: gen byte first_organ = (_n==1)
bys surg_npi: egen num_organs = total(first_organ)
drop first_organ

bys surg_npi: gen num_cases = _N


* 10. Time variables

gen month = month(rec_tx_dt)
gen dow = dow(rec_tx_dt)
label var dow "Day of week (0=Sunday)"


* 11. Save surgery_master.dta

order px_id donor_id surg_npi can_listing_ctr_id ///
      rec_tx_dt tx_date year month dow ///
      wl_org organ living ///
      intraday_sequence intraday_seq time_lag switch switch_14d ///
      can_1yr_die can_6mo_die can_2yr_die can_3yr_die can_1yr_graftfail ///
      can_age_at_listing can_male can_race_* can_bmi can_bld_* ///
      can_hypert can_diabetes can_edu_college can_pay_* can_prev_tx ///
      don_age don_male don_race_* don_bmi don_diab don_hypert don_hcv don_bld_* don_dcd ///
      KDPI EPTS LDRI MELD dialdur cold_ischemia_hours num_cases num_organs

compress
label data "Task-switching analysis dataset (clamp-based sequencing)"
save surgery_master.dta, replace

di "surgery_master.dta created. N = " _N


* 12. Surgeon factors

sort surg_npi tx_date intraday_sequence

* Surgeon-level totals (for specialization classification)
bys surg_npi: egen surg_ki_related = total(inlist(organ, 1, 3, 4))
bys surg_npi: egen surg_li_related = total(inlist(organ, 2, 5))

* Multi-specialty surgeon
gen byte multi_specialty_surgeon = (surg_ki_related > 0 & surg_li_related > 0)
label var multi_specialty_surgeon "Multi-specialty surgeon (does both organ groups)"

* Surgeon organ shares
bys surg_npi: egen surg_total = count(px_id)
bys surg_npi: egen surg_ki_count = total(organ==1)
bys surg_npi: egen surg_li_count = total(organ==2)
gen share_ki = surg_ki_count / surg_total
gen share_li = surg_li_count / surg_total
label var share_ki "Surgeon's share of kidney cases"
label var share_li "Surgeon's share of liver cases"
drop surg_total surg_ki_count surg_li_count surg_ki_related surg_li_related

* Note: high_focal_exp and high_switch_rate are computed in clean.jl


* 13. Center factors

bys can_listing_ctr_id: egen ctr_ki_related = total(inlist(organ, 1, 3, 4))
bys can_listing_ctr_id: egen ctr_li_related = total(inlist(organ, 2, 5))

gen center_type = cond(ctr_ki_related > 0 & ctr_li_related > 0, "mixed", ///
                  cond(ctr_li_related == 0, "kidney_only", "liver_only"))
label var center_type "Center specialization type"

drop ctr_ki_related ctr_li_related


* 14. Organ-pair similarity

sort surg_npi tx_date intraday_sequence
bys surg_npi (tx_date intraday_sequence): gen prev_organ = wl_org[_n-1]

gen organ_pair = prev_organ + "-" + wl_org if switch==1
gen byte within_group = inlist(organ_pair, "KI-KP", "KP-KI", "KI-PA", "PA-KI", "KP-PA", "PA-KP") if switch==1
label var within_group "Within-group switch (1) vs across-group (0)"

cap drop switch_raw prev_organ organ_pair


* 15. Save analysis_master.dta

compress
label data "Analysis dataset with heterogeneity variables"
save analysis_master.dta, replace

di "analysis_master.dta created. N = " _N


* 16. Prepare surgery data for IV

keep px_id can_listing_ctr_id rec_tx_dt wl_org surgery_datetime

gen tx_date = dofc(rec_tx_dt)
format tx_date %td

tempfile surgery_data
save `surgery_data'


* 17. Prepare organ offer data

use MatchRunMerged.dta, clear

gen offer_date = dofc(match_tm)
format offer_date %td

keep can_listing_ctr_id offer_date match_tm organ
rename organ offer_organ
rename match_tm offer_datetime

tempfile offer_data
save `offer_data'


* 18. Match offers to surgeries (within 24h lookback)

use `surgery_data', clear

gen lookback_date_1 = tx_date
gen lookback_date_2 = tx_date - 1

forvalues d = 1/2 {
    preserve

    rename lookback_date_`d' offer_date

    merge m:m can_listing_ctr_id offer_date using `offer_data', ///
        keepusing(offer_organ offer_datetime)

    keep if _merge == 3 | _merge == 1
    drop _merge

    gen hours_before = (surgery_datetime - offer_datetime) / (60*60*1000)
    keep if hours_before >= 0 & hours_before <= 24

    tempfile matched_`d'
    save `matched_`d''

    restore
}

use `matched_1', clear
append using `matched_2'

duplicates drop px_id offer_datetime offer_organ, force


* 19. Calculate offer shares

foreach org in KI KP PA LI IN {
    gen byte is_`org' = (offer_organ == "`org'")
}

collapse (sum) offers_KI=is_KI offers_KP=is_KP offers_PA=is_PA ///
               offers_LI=is_LI offers_IN=is_IN ///
         (first) wl_org, ///
         by(px_id)

egen total_offers = rowtotal(offers_*)

foreach org in KI KP PA LI IN {
    gen share_`org' = offers_`org' / total_offers if total_offers > 0
    replace share_`org' = 0 if total_offers == 0
}


* 20. Construct IV

gen pct_diff_offers = .
foreach org in KI KP PA LI IN {
    replace pct_diff_offers = 1 - share_`org' if wl_org == "`org'"
}

label var pct_diff_offers "Share of recent offers for different organs (IV)"

keep px_id pct_diff_offers total_offers

label data "Instrumental variable: share of different-organ offers"
compress
save IV_offers.dta, replace


* 21. Merge IV into output files

use surgery_master.dta, clear
merge 1:1 px_id using IV_offers.dta, nogen keep(1 3)
label var pct_diff_offers "Share of recent offers for different organs (IV)"
label var total_offers "Total organ offers in 24h window"
compress
save surgery_master.dta, replace

use analysis_master.dta, clear
merge 1:1 px_id using IV_offers.dta, nogen keep(1 3)
label var pct_diff_offers "Share of recent offers for different organs (IV)"
label var total_offers "Total organ offers in 24h window"
compress
save analysis_master.dta, replace

di _n "Data preparation complete."
di "Output: surgery_master.dta, analysis_master.dta, IV_offers.dta"
