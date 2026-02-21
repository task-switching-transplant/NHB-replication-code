*** specification curve analysis using the function from the package specurve ***
*** set working directory to the data folder ***
cd "~/data"

***  install the package for specurve ***
net install specurve, from("https://raw.githubusercontent.com/mgao6767/specurve/master") replace


***  read data ***
use delimited dt1_prep.csv, clear


* create intraday sequence variable, grouping those >= 3 into one category
cap drop seq
gen seq = cond(intraday_sequence>=3,3,intraday_sequence)


*** spec curve analysis

* keep the main sample (minimum 50 cases per surgeon)
keep if num_cases>=50 & switch !=.


* can divide into 2 parts


gen patient_race = can_race_black
replace patient_race = 2 if can_race_hispanic == 1
replace patient_race = 3 if can_race_asian == 1
la define patient_race_e  0 "Other" 1 "Black" 2 "Hispanic" 3 "Asian"
la value patient_race patient_race_e


gen patient_insurance_type = can_pay_medicaid
replace patient_insurance_type = 2 if can_pay_medicare == 1
replace patient_insurance_type = 3 if can_pay_private == 1
la define patient_insurance_type_e  0 "Other" 1 "Medicaid" 2 "Medicare" 3 "Private"
la value patient_insurance_type patient_insurance_type_e


gen patient_blood = can_bld_a
replace patient_blood = 2 if can_bld_b == 1
replace patient_blood = 3 if can_bld_o == 1
la define patient_blood_e  0 "Other" 1 "A" 2 "B" 3 "O"
la value patient_blood patient_blood_e


gen donor_race = don_race_black
replace donor_race = 2 if don_race_hispanic == 1
replace donor_race = 3 if don_race_asian == 1
la define donor_race_e  0 "Other" 1 "Black" 2 "Hispanic" 3 "Asian"
la value donor_race donor_race_e


gen donor_blood = don_bld_a
replace donor_blood = 2 if don_bld_b == 1
replace donor_blood = 3 if don_bld_o == 1
la define donor_blood_e  0 "Other" 1 "A" 2 "B" 3 "O"
la value donor_blood donor_blood_e


rename can_age_at_listing patient_age
rename can_male patient_gender
rename can_bmi patient_bmi
rename can_hypert patient_hypertension
rename can_diab_new patient_diabetes
rename can_edu_collegeorhigher patient_education
rename can_prev_tx patient_previous_transplant


rename don_age donor_age
rename don_male donor_gender
rename don_bmi donor_bmi
rename don_hypert donor_hypertension
rename don_diab donor_diabetes
rename don_hcv donor_hepatitisC
rename living donor_livingornot



* total 2048 regressions, break into two parts due to memory constraint
* use the obtained spec_curve_run.txt file from prep_spec_file.jl
* change the file type to .yml to use specurve function in STATA, and manually split into 2 parts

specurve using spec_curve_run_p1.yml, nodependent nofocal nocluster nocondition saving(sw1n_speccurve_1)

* export the estimates to csv file, use R to load them and plot the specification curve, and show the estimation results in Table
export delimited using "specurvep1.csv", replace


* before running the second part, need to reload the data
specurve using spec_curve_run_p2.yml, nodependent nofocal nocluster nocondition saving(sw1n_speccurve_2)

export delimited using "specurvep2.csv", replace
