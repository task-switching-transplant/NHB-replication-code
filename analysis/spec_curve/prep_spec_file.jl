# set the working directory
cd("~/data")

# install and use the packages needed
using Printf, Pkg, DataFrames, Dates, CSV

### this code generates the YAML config file for Stata's specurve package ###

baseline_vars = ["i.organ", "donor_livingornot", "i.donor_blood", "i.patient_blood"];

extras = ["i.seq",
    ["patient_age","patient_gender","i.patient_race","patient_bmi"],
    "i.patient_education",
    ["patient_previous_transplant","patient_hypertension","patient_diabetes"],
    "i.patient_insurance_type",
    ["donor_age", "donor_gender", "i.donor_race", "donor_bmi"],
    ["donor_diabetes","donor_hypertension","donor_hepatitisC"],
    ["ldri", "kdpi", "dialdur","epts","meld"]
];

transformVar(name::String) = replace(replace(name, "i." => ""), "_" => "")

# generate 2^8 = 256 combinations of control variables
# combined with 3 FE options, leading to 2^(8+3) = 2048 total specifications

n = 8
open("spec_curve_run.txt", "w") do f
    println(f, "Choices:
  Dependent Variable:
    - Post-transplant 1-year mortality rate: can_1yr_die
  Focal Variable:
    - Switch: switch
  Control Variables:")

    for c in 0:(2^n - 1)
        included_labels = String[]
        included_vars   = String[]

        for i in 1:n
            if ((c >> (i - 1)) & 1) == 1
                if length(extras[i]) > 6
                    push!(included_labels, extras[i])
                    push!(included_vars, extras[i])
                else
                    append!(included_labels, extras[i])
                    append!(included_vars, extras[i])
                end
            end
        end

        label_str = "Baseline"
        included_labels = transformVar.(included_labels)
        if !isempty(included_labels)
            label_str *= ", " * join(included_labels, ", ")
        end

        vars_str = join(baseline_vars, " ")
        if !isempty(included_vars)
            vars_str *= " " * join(included_vars, " ")
        end

        println(f, "    - $label_str: $vars_str")
    end

    println(f, "  Fixed Effects:
    - None:
    - Surgeon: i.surg_npi
    - Time: i.year i.month i.dow
    - Center: i.center
    - Surgeon & Time: i.surg_npi i.year i.month i.dow
    - Center & Time: i.center i.year i.month i.dow
    - Center & Surgeon: i.center i.surg_npi
    - All: i.center i.surg_npi i.year i.month i.dow
  Standard Error Clustering:
    - By surgeon: surg_npi
Conditions:")

end

