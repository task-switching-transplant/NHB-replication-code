********************************************************************************
* main.do
*
* Purpose: Main regression analyses for task-switching paper
********************************************************************************

clear all
set more off
set seed 6789

* Required packages
foreach pkg in reghdfe ivreghdfe psmatch2 estout {
    capture which `pkg'
    if _rc ssc install `pkg'
}

cd "$DATA"


* LOAD DATA

use analysis_master.dta, clear


* VARIABLE SETUP

* Cap intraday sequence at 3+ for regression
cap drop intraday_seq
gen intraday_seq = intraday_sequence
replace intraday_seq = 3 if intraday_seq > 3
label define seq_lbl 1 "1st" 2 "2nd" 3 "3rd+", replace
label values intraday_seq seq_lbl

* Candidate controls
global CAND "can_age_at_listing can_male can_race_asian can_race_black can_race_hispanic can_bmi can_hypert can_diabetes can_edu_college can_pay_medicaid can_pay_medicare can_pay_private can_bld_A can_bld_B can_bld_O can_prev_tx"

* Donor controls (including health conditions: diabetes, hypertension, HCV)
global DONOR "living don_age don_male don_race_asian don_race_black don_race_hispanic don_bmi don_bld_A don_bld_B don_bld_O don_diab don_hypert don_hcv"

* Organ-specific risk factors (using variables from prep1.do)
cap drop kdpi_kikp dialdur_kikp meld_liver
gen kdpi_kikp = cond(inlist(organ, 1, 3) & living==0 & KDPI != ., KDPI, 0)
gen dialdur_kikp = cond(inlist(organ, 1, 3) & dialdur != ., dialdur, 0)
gen meld_liver = cond(organ==2 & MELD != ., MELD, 0)
global RISK "kdpi_kikp dialdur_kikp meld_liver"

* Key model variables
global KEY "i.organ i.intraday_seq"

* Fixed effects
global FE "i.can_listing_ctr_id i.surg_npi i.year i.month i.dow"
global FE_NODOW "i.can_listing_ctr_id i.surg_npi i.year i.month"

* Sample restriction (minimum 50 cases per surgeon)
global SAMPLE "if num_cases >= 50"


* VARIABLE LABELS

cap label var can_6mo_die "6-Month Mortality"
cap label var can_1yr_die "1-Year Mortality"
cap label var can_2yr_die "2-Year Mortality"
cap label var can_3yr_die "3-Year Mortality"
cap label var can_1yr_graftfail "1-Year Graft Failure"
label var switch "Switch"


* TABLE 1: Summary Statistics

estpost summarize can_1yr_die switch time_lag ///
    can_age_at_listing can_male can_race_black can_race_hispanic can_bmi ///
    don_age don_male don_race_black don_race_hispanic don_bmi ///
    $SAMPLE, detail
eststo stats_all

estpost summarize can_1yr_die time_lag ///
    can_age_at_listing can_male can_race_black can_race_hispanic can_bmi ///
    don_age don_male don_race_black don_race_hispanic don_bmi ///
    $SAMPLE & switch==0
eststo stats_noswitch

estpost summarize can_1yr_die time_lag ///
    can_age_at_listing can_male can_race_black can_race_hispanic can_bmi ///
    don_age don_male don_race_black don_race_hispanic don_bmi ///
    $SAMPLE & switch==1
eststo stats_switch

esttab stats_all stats_noswitch stats_switch using "$OUTPUT/table1_summary.tex", ///
    replace cells("mean(fmt(2)) sd(fmt(2))") ///
    mtitles("Full Sample" "No Switch" "Switch") ///
    label nonumber compress booktabs


* FIGURE 1: Kaplan-Meier Survival Curves

* Prepare survival data
cap drop time_to_event
gen time_to_event = cond(can_days_die == ., 366, min(can_days_die, 366))

stset time_to_event $SAMPLE, failure(can_1yr_die==1) exit(time 365)

* Kaplan-Meier curves by switch status
sts graph, by(switch) ///
    ylabel(0.90(0.02)1.00) ///
    xlabel(0(90)365) ///
    xtitle("Days Since Transplant") ///
    ytitle("Survival Probability") ///
    legend(order(1 "No Switch" 2 "Switch") position(6) cols(2)) ///
    title("")
graph export "$OUTPUT/figure1_survival.pdf", replace

* Cox model for hazard ratio (reported in figure caption)
stcox switch $CAND $DONOR i.organ, vce(cluster surg_npi)
di "Hazard Ratio: " exp(_b[switch])

stset, clear


* FIGURE 2: Heterogeneity by Organ Similarity (Across vs Within Group)

* Create switch type (no switch / within-group / across-group)
cap drop switch_type
gen switch_type = 0 if switch==0
replace switch_type = 1 if switch==1 & within_group==1  // within-group
replace switch_type = 2 if switch==1 & within_group==0  // across-group
label define swtype 0 "No Switch" 1 "Within-Group" 2 "Across-Group", replace
label values switch_type swtype

reghdfe can_1yr_die i.switch_type $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

* Test within vs across
test 1.switch_type = 2.switch_type

* Marginal effects plot
margins switch_type
marginsplot, recast(bar) ///
    title("") ///
    ytitle("Predicted 1-Year Mortality") ///
    xlabel(0 "No Switch" 1 "Within-Group" 2 "Across-Group", angle(0))
graph export "$OUTPUT/figure2_similarity.pdf", replace

* FIGURE 3: Heterogeneity by Time Lag

reghdfe can_1yr_die i.switch##i.time_lag_cat $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

margins switch, at(time_lag_cat=(0 1 2 3))
marginsplot, recast(line) recastci(rarea) ///
    title("") ///
    xtitle("Days Since Previous Surgery") ///
    ytitle("Predicted 1-Year Mortality") ///
    xlabel(0 "0" 1 "1" 2 "2" 3 "3+") ///
    legend(order(1 "No Switch" 2 "Switch") position(6) cols(2))
graph export "$OUTPUT/figure3_timelag.pdf", replace


* FIGURE 4: Heterogeneity by Intraday Sequence

reghdfe can_1yr_die i.switch##i.intraday_seq i.organ $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

margins switch, at(intraday_seq=(1 2 3))
marginsplot, recast(line) recastci(rarea) ///
    title("") ///
    xtitle("Case Position Within Day") ///
    ytitle("Predicted 1-Year Mortality") ///
    xlabel(1 "1st" 2 "2nd" 3 "3rd+") ///
    legend(order(1 "No Switch" 2 "Switch") position(6) cols(2))
graph export "$OUTPUT/figure4_intraday.pdf", replace


* TABLE S1: Main Results with Moderators (table:main_moderator)

* Column 1: Main specification
eststo m1: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

* Column 2: By focal organ experience
eststo m2: reghdfe can_1yr_die i.switch##i.high_focal_exp $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

* Column 3: By surgeon specialization (multi-specialty vs single-specialty)
eststo m3: reghdfe can_1yr_die i.switch##i.multi_specialty_surgeon $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

* Column 4: By historical switch rate
eststo m4: reghdfe can_1yr_die i.switch##i.high_switch_rate $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

esttab m1 m2 m3 m4 using "$OUTPUT/tableS1_main_moderator.tex", replace ///
    keep(switch 1.switch 1.switch#1.high_focal_exp 1.switch#1.multi_specialty_surgeon 1.switch#1.high_switch_rate) ///
    se star(* 0.05 ** 0.01 *** 0.001) ///
    stats(N r2_a, fmt(0 4) labels("Observations" "Adjusted R$^2$")) ///
    mtitles("Main" "Experience" "Specialization" "Switch Rate") ///
    label booktabs


* TABLE S2: Day-of-Week and Time Controls (table:tod+dow)

* Create daytime indicator (business hours: 8am-5pm)
* surgery_hour is created in prep1.do from surgery_datetime
cap drop daytime
gen byte daytime = inrange(surgery_hour, 8, 16) if surgery_hour != .

* Column 1: No DOW FE, No daytime control
eststo dow1: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE_NODOW) vce(cluster surg_npi)

* Column 2: No DOW FE, With daytime control
eststo dow2: reghdfe can_1yr_die switch daytime $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE_NODOW) vce(cluster surg_npi)

* Column 3: With DOW FE, No daytime control
eststo dow3: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

* Column 4: With DOW FE, With daytime control
eststo dow4: reghdfe can_1yr_die switch daytime $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

esttab dow1 dow2 dow3 dow4 using "$OUTPUT/tableS2_dow.tex", replace ///
    keep(switch) se star(* 0.05 ** 0.01 *** 0.001) ///
    stats(N r2_a, fmt(0 4) labels("Observations" "Adjusted R$^2$")) ///
    mtitles("(1)" "(2)" "(3)" "(4)") ///
    label booktabs


* TABLE S3: Reset Threshold Comparison (table:rob_7d14d)

eststo r7: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

eststo r14: reghdfe can_1yr_die switch_14d $KEY $RISK $CAND $DONOR ///
    $SAMPLE & switch_14d != ., ///
    absorb($FE) vce(cluster surg_npi)

esttab r7 r14 using "$OUTPUT/tableS3_reset.tex", replace ///
    keep(switch switch_14d) se star(* 0.05 ** 0.01 *** 0.001) ///
    stats(N r2_a, fmt(0 4) labels("Observations" "Adjusted R$^2$")) ///
    mtitles("7-day Reset" "14-day Reset") ///
    label booktabs


* TABLE S5: Multi-Specialty Subsamples (table:rob_multi)

* Multi-specialty centers only
eststo sub1: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR ///
    $SAMPLE & center_type=="mixed", ///
    absorb($FE) vce(cluster surg_npi)

* Multi-specialty surgeons only
eststo sub2: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR ///
    $SAMPLE & multi_specialty_surgeon==1, ///
    absorb($FE) vce(cluster surg_npi)

esttab sub1 sub2 using "$OUTPUT/tableS5_multi.tex", replace ///
    keep(switch) se star(* 0.05 ** 0.01 *** 0.001) ///
    stats(N r2_a, fmt(0 4) labels("Observations" "Adjusted R$^2$")) ///
    mtitles("Multi-Specialty Centers" "Multi-Specialty Surgeons") ///
    label booktabs

* TABLE S6-S7: Propensity Score Matching (table:psm_assoc_coef, table:match_rslt)

preserve

* Estimate propensity score
logit switch $CAND $DONOR i.organ $SAMPLE
predict pscore, pr

* Matching with radius caliper (0.02 - used for figures and balance tests)
psmatch2 switch $SAMPLE, pscore(pscore) radius caliper(0.02) common

* Generate matched indicator
cap drop matched
gen matched = (_weight > 0 & _weight != .)

* Figure S3: Density plot
twoway (kdensity pscore if switch==1, lcolor(blue) lpattern(solid)) ///
       (kdensity pscore if switch==0, lcolor(red) lpattern(dash)), ///
       legend(order(1 "Switch" 2 "No Switch") position(6)) ///
       title("Before Matching") name(pre, replace) nodraw

twoway (kdensity pscore if matched==1 & switch==1 [aw=_weight], lcolor(blue)) ///
       (kdensity pscore if matched==1 & switch==0 [aw=_weight], lcolor(red) lpattern(dash)), ///
       legend(order(1 "Switch" 2 "No Switch") position(6)) ///
       title("After Matching") name(post, replace) nodraw

graph combine pre post, cols(1)
graph export "$OUTPUT/figureS3_psm_density.pdf", replace

* Table S6 & Figure S4: Covariate balance tests after PSM
* Normalize continuous variables to [0,1] for comparability
foreach var in can_age_at_listing can_bmi don_age don_bmi {
    sum `var', meanonly
    cap drop `var'_u
    gen `var'_u = (`var' - r(min)) / (r(max) - r(min))
}

* Regress each covariate on switch with PSM weights
local assoc_vars "can_age_at_listing_u can_male can_race_asian can_race_black can_race_hispanic can_bmi_u can_bld_A can_bld_B can_bld_O don_age_u don_male don_race_asian don_race_black don_race_hispanic don_bmi_u don_bld_A don_bld_B don_bld_O"

foreach var of local assoc_vars {
    cap drop sw_temp
    gen sw_temp = switch
    qui reghdfe `var' sw_temp [aw=_weight] $SAMPLE & matched==1, ///
        absorb($FE) vce(cluster surg_npi)
    eststo assoc_`var'
}

* Table S6: Export covariate balance coefficients
esttab assoc_* using "$OUTPUT/tableS6_balance.tex", replace ///
    keep(sw_temp) se star(* 0.05 ** 0.01 *** 0.001) ///
    mtitles("CandAge" "CandMale" "CandAsian" "CandBlack" "CandHisp" "CandBMI" ///
            "CandBldA" "CandBldB" "CandBldO" ///
            "DonAge" "DonMale" "DonAsian" "DonBlack" "DonHisp" "DonBMI" ///
            "DonBldA" "DonBldB" "DonBldO") ///
    label booktabs nonumber

* Figure S4: Coefficient plot (subset for readability)
coefplot assoc_can_age_at_listing_u assoc_can_male assoc_can_race_black ///
    assoc_can_race_hispanic assoc_can_bmi_u assoc_don_age_u assoc_don_male ///
    assoc_don_race_black assoc_don_race_hispanic assoc_don_bmi_u, ///
    keep(sw_temp) ///
    xline(0, lcolor(gray) lpattern(dash)) ///
    xlabel(-0.05(0.025)0.05) ///
    xtitle("Association with Switch (after PSM)") ///
    legend(off) ///
    ciopts(lcolor(steelblue) lwidth(medium)) ///
    msymbol(S) mcolor(steelblue) ///
    coeflabels( ///
        assoc_can_age_at_listing_u = "Candidate Age" ///
        assoc_can_male = "Candidate Male" ///
        assoc_can_race_black = "Candidate Black" ///
        assoc_can_race_hispanic = "Candidate Hispanic" ///
        assoc_can_bmi_u = "Candidate BMI" ///
        assoc_don_age_u = "Donor Age" ///
        assoc_don_male = "Donor Male" ///
        assoc_don_race_black = "Donor Black" ///
        assoc_don_race_hispanic = "Donor Hispanic" ///
        assoc_don_bmi_u = "Donor BMI" ///
    )
graph export "$OUTPUT/figureS4_association.pdf", replace

* Clean up normalized variables
drop *_u sw_temp

* Save radius 0.02 weights for later
tempfile psm_rad02
gen weight_rad02 = _weight
save `psm_rad02'


* Table S7: PSM variants (KNN K=3,5,10; Radius 0.05, 0.02)

* Column 5: Radius caliper 0.02 (already done above)
eststo psm_r02: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR ///
    [pw=_weight] $SAMPLE & matched==1, ///
    absorb($FE) vce(cluster surg_npi)

* Column 4: Radius caliper 0.05
cap drop _* matched
psmatch2 switch $SAMPLE, pscore(pscore) radius caliper(0.05) common
gen matched = (_weight > 0 & _weight != .)
eststo psm_r05: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR ///
    [pw=_weight] $SAMPLE & matched==1, ///
    absorb($FE) vce(cluster surg_npi)

* Column 1: KNN K=3
cap drop _* matched
psmatch2 switch $SAMPLE, pscore(pscore) neighbor(3) common
gen matched = (_weight > 0 & _weight != .)
eststo psm_k3: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR ///
    [pw=_weight] $SAMPLE & matched==1, ///
    absorb($FE) vce(cluster surg_npi)

* Column 2: KNN K=5
cap drop _* matched
psmatch2 switch $SAMPLE, pscore(pscore) neighbor(5) common
gen matched = (_weight > 0 & _weight != .)
eststo psm_k5: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR ///
    [pw=_weight] $SAMPLE & matched==1, ///
    absorb($FE) vce(cluster surg_npi)

* Column 3: KNN K=10
cap drop _* matched
psmatch2 switch $SAMPLE, pscore(pscore) neighbor(10) common
gen matched = (_weight > 0 & _weight != .)
eststo psm_k10: reghdfe can_1yr_die switch $KEY $RISK $CAND $DONOR ///
    [pw=_weight] $SAMPLE & matched==1, ///
    absorb($FE) vce(cluster surg_npi)

esttab psm_k3 psm_k5 psm_k10 psm_r05 psm_r02 using "$OUTPUT/tableS7_psm.tex", replace ///
    keep(switch) se star(* 0.05 ** 0.01 *** 0.001) ///
    stats(N r2_a, fmt(0 4) labels("Observations" "Adjusted R$^2$")) ///
    mtitles("KNN (K=3)" "KNN (K=5)" "KNN (K=10)" "Radius (0.05)" "Radius (0.02)") ///
    label booktabs

restore

* TABLE S8-S9: Instrumental Variable Analysis (table:iv_tests, table:iv2stage)

capture confirm file "IV_offers.dta"
if !_rc {
    preserve
    merge 1:1 px_id using IV_offers.dta, nogen keep(1 3)

    * Table S8: First stage and diagnostics
    eststo iv_fs: reghdfe switch pct_diff_offers $KEY $RISK $CAND $DONOR $SAMPLE, ///
        absorb($FE) vce(cluster surg_npi)

    test pct_diff_offers
    local fstat = r(F)
    estadd scalar fstat = `fstat'

    esttab iv_fs using "$OUTPUT/tableS8_iv_first.tex", replace ///
        keep(pct_diff_offers) se star(* 0.05 ** 0.01 *** 0.001) ///
        stats(N fstat, fmt(0 2) labels("Observations" "F-statistic")) ///
        mtitles("First Stage") ///
        label booktabs

    * Table S9: 2SLS
    eststo iv_2sls: ivreghdfe can_1yr_die (switch = pct_diff_offers) ///
        $KEY $RISK $CAND $DONOR $SAMPLE, ///
        absorb($FE) cluster(surg_npi)

    esttab iv_2sls using "$OUTPUT/tableS9_iv_2sls.tex", replace ///
        keep(switch) se star(* 0.05 ** 0.01 *** 0.001) ///
        stats(N, fmt(0) labels("Observations")) ///
        mtitles("2SLS") ///
        label booktabs

    restore
}


* TABLE S11: Probit and Cox Models (table:alt_spec)

* Probit
eststo probit: probit can_1yr_die switch $KEY $CAND $DONOR ///
    i.surg_npi i.year $SAMPLE, vce(cluster surg_npi)
margins, dydx(switch) post
eststo probit_mfx

* Cox proportional hazard
cap drop time_to_event
gen time_to_event = cond(can_days_die == ., 366, min(can_days_die, 366))
stset time_to_event $SAMPLE, failure(can_1yr_die==1) exit(time 365)

eststo cox: stcox switch $CAND $DONOR i.organ i.surg_npi i.year, ///
    vce(cluster surg_npi)

stset, clear

esttab probit_mfx cox using "$OUTPUT/tableS11_altmodels.tex", replace ///
    keep(switch) se star(* 0.05 ** 0.01 *** 0.001) ///
    mtitles("Probit (ME)" "Cox (HR)") ///
    label booktabs


* TABLE S12: Alternative Outcomes (table:alt_outcomes)

* 1-year graft failure
cap confirm variable can_1yr_graftfail
if !_rc {
    eststo out_gf: reghdfe can_1yr_graftfail switch $KEY $RISK $CAND $DONOR $SAMPLE, ///
        absorb($FE) vce(cluster surg_npi)
}

* 6-month mortality
eststo out_6m: reghdfe can_6mo_die switch $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

* 2-year mortality
eststo out_2y: reghdfe can_2yr_die switch $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

* 3-year mortality
eststo out_3y: reghdfe can_3yr_die switch $KEY $RISK $CAND $DONOR $SAMPLE, ///
    absorb($FE) vce(cluster surg_npi)

cap confirm variable can_1yr_graftfail
if !_rc {
    esttab out_gf out_6m out_2y out_3y using "$OUTPUT/tableS12_outcomes.tex", replace ///
        keep(switch) se star(* 0.05 ** 0.01 *** 0.001) ///
        stats(N r2_a, fmt(0 4) labels("Observations" "Adjusted R$^2$")) ///
        mtitles("1-Yr Graft Fail" "6-Mo Mortality" "2-Yr Mortality" "3-Yr Mortality") ///
        label booktabs
}
else {
    esttab out_6m out_2y out_3y using "$OUTPUT/tableS12_outcomes.tex", replace ///
        keep(switch) se star(* 0.05 ** 0.01 *** 0.001) ///
        stats(N r2_a, fmt(0 4) labels("Observations" "Adjusted R$^2$")) ///
        mtitles("6-Mo Mortality" "2-Yr Mortality" "3-Yr Mortality") ///
        label booktabs
}


* TABLE S13: Organ Subgroups (table:subgr)

* By organ type (Kidney=1, Liver=2, Kidney-Pancreas=3, Pancreas=4, Intestine=5)
local organ_names "ki li kp pa in"
forvalues org = 1/5 {
    local name : word `org' of `organ_names'
    eststo org_`name': reghdfe can_1yr_die switch $RISK $CAND $DONOR ///
        $SAMPLE & organ==`org', ///
        absorb($FE) vce(cluster surg_npi)
}

esttab org_ki org_li org_kp org_pa org_in using "$OUTPUT/tableS13_subgroups.tex", replace ///
    keep(switch) se star(* 0.05 ** 0.01 *** 0.001) ///
    stats(N r2_a, fmt(0 4) labels("Observations" "Adjusted R$^2$")) ///
    mtitles("Kidney" "Liver" "SPK" "Pancreas" "Intestine") ///
    label booktabs

* FIGURE S1: Primary vs Secondary Switch Direction (fig:switch_by_direction)

* Create primary/secondary indicator based on surgeon's dominant organ
* share_ki and share_li are created in prep1.do
cap drop primary_switch
gen primary_switch = .

* Primary = switching FROM dominant organ; Secondary = switching TO dominant organ
* For kidney-dominant surgeons
replace primary_switch = 1 if switch==1 & share_ki > 0.5 & prev_organ=="KI"
replace primary_switch = 0 if switch==1 & share_ki > 0.5 & wl_org=="KI"

* For liver-dominant surgeons
replace primary_switch = 1 if switch==1 & share_li > 0.5 & prev_organ=="LI"
replace primary_switch = 0 if switch==1 & share_li > 0.5 & wl_org=="LI"

label define primsec 0 "Secondary" 1 "Primary", replace
label values primary_switch primsec

reghdfe can_1yr_die i.primary_switch $KEY $RISK $CAND $DONOR ///
    $SAMPLE & switch==1 & primary_switch != ., ///
    absorb($FE) vce(cluster surg_npi)

margins primary_switch
marginsplot, recast(bar) ///
    title("") ///
    ytitle("Predicted 1-Year Mortality") ///
    xlabel(0 "Secondary" 1 "Primary", angle(0))
graph export "$OUTPUT/figureS1_direction.pdf", replace

* CLEANUP

cap drop switch_type intraday_seq kdpi_kikp dialdur_kikp meld_liver time_to_event pscore matched primary_switch daytime

di _n "=========================================="
di "Analysis complete."
di "Output files saved to: $OUTPUT"
di "=========================================="
di _n "Output file mapping to paper:"
di "  Table 1:  table1_summary.tex"
di "  Figure 1: figure1_survival.pdf"
di "  Figure 2: figure2_similarity.pdf"
di "  Figure 3: figure3_timelag.pdf"
di "  Figure 4: figure4_intraday.pdf"
di "  Table S1: tableS1_main_moderator.tex"
di "  Table S2: tableS2_dow.tex (4 columns: DOW x Daytime)"
di "  Table S3: tableS3_reset.tex"
di "  Table S5: tableS5_multi.tex"
di "  Table S6: tableS6_balance.tex"
di "  Table S7: tableS7_psm.tex (5 columns: KNN 3/5/10, Radius 0.05/0.02)"
di "  Table S8: tableS8_iv_first.tex"
di "  Table S9: tableS9_iv_2sls.tex"
di "  Table S11: tableS11_altmodels.tex"
di "  Table S12: tableS12_outcomes.tex (4 cols: GraftFail, 6mo/2yr/3yr Mort)"
di "  Table S13: tableS13_subgroups.tex (5 cols: KI/LI/SPK/PA/IN)"
di "  Figure S1: figureS1_direction.pdf"
di "  Figure S3: figureS3_psm_density.pdf"
di "  Figure S4: figureS4_association.pdf"
di "  (Table S4: Static - dataset snapshot)"
di "  (Table S10: from spec_curve_reg.do)"
di "  (Table S14: Static - on-call schedules)"
di "  (Figure S2: from plot_runstest.R)"
di "  (Figure S5: from spec_curve_plot_table.R)"
di "=========================================="
