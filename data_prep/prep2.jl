#=
prep2.jl

Purpose: Final data cleaning
         - Missing value imputation
         - Shift structure construction
         - Cumulative experience and switch rate
         - Surgeon/center classification

Output: dt1_prep.csv, ctrdf.csv, surgdf.csv
=#

cd("~/data")

using Printf, Pkg, HDF5, DataFrames, Dates, DelimitedFiles, CSV, JLD2, FileIO
using BrowseTables, Tables, JDF, Plots, DataStructures, Arrow
using LinearAlgebra, Statistics, StatsBase, Suppressor, Random, Distributions, HypothesisTests

# 1. Load and prepare data

dt1 = CSV.read("surgery_master.csv", DataFrame);
dt1 = dt1[.!ismissing.(dt1.px_id),:];

# Parse dates
dt1.surgday = Date.(dt1.rec_tx_dt, "mm/dd/yy");
dt1.surgday = dt1.surgday .+ Year(2000);

# Create time variables
dt1.year = year.(dt1.surgday);
dt1.dow = dayofweek.(dt1.surgday);
dt1.woy = week.(dt1.surgday);
dt1.woyall = string.(dt1.year) .* "-" .* string.(dt1.woy);
dt1.hours = [ismissing(x) ? missing : hour(x) for x in dt1.sdt];

dt1.weekidx = floor.((dt1.surgday - Date(2007, 1, 1)) / Day(7)) .+ 1;
dt1.weekidx = Int.(dt1.weekidx);
dt1[!, :biweekidx] = ceil.(Int, dt1.weekidx ./ 2);

dt1.wl_org = string.(dt1.wl_org);

# 2. Clean center names

dtki = DataFrame(CSV.File("tx_ki.csv"));
instn = DataFrame(CSV.File("instnt.csv"));

ctrcode = Dict{Int,String}();
for i in unique(dt1.can_listing_ctr_id)
    if length(unique(dt1.ctr_cd[dt1.can_listing_ctr_id.==i]))==2
        ctrcode[i] = collect(skipmissing(unique(dt1.ctr_cd[dt1.can_listing_ctr_id.==i])))[1]
    else
        ctrcode[i] = unique(dt1.ctr_cd[dt1.can_listing_ctr_id.==i])[1]
    end
end

dt1.newctr = deepcopy(dt1.woyall);
for l in findall(ismissing.(dt1.ctr_cd))
    dt1.newctr[l] = instn.ctr_cd[instn.ctr_id.==dt1.can_listing_ctr_id[l]][1]
end

for l in unique(dt1.can_listing_ctr_id)
    dt1.newctr[dt1.can_listing_ctr_id.==l] .= ctrcode[l]
end

# 3. Create switch indicator and convert to lowercase

dt1.sw1n = deepcopy(dt1.switch);
rename!(dt1, Symbol.(lowercase.(string.(names(dt1)))));

# 4. Create shift structures

surglst = unique(dt1.surg_npi)
surglst = Int.(surglst);

# Sequence of all cases for each surgeon
dt1.surg_caseseq_dt = zeros(Int,nrow(dt1));
dt1.surg_caseseq_dt .= 1;
for i in surglst
    dt1.surg_caseseq_dt[dt1.surg_npi .== i] = collect(1:sum(dt1.surg_npi .== i))
end

dt1.seqinday = deepcopy(dt1.intraday_sequence);

# Create shift index for each surgeon
dt1.sftidx = zeros(Int, nrow(dt1));
dt1.sftidx[1] = 1;
time_lag_thres = 7;
s = 2
while s<=nrow(dt1)
    if ismissing(dt1.time_lag[s])
        dt1.sftidx[s] = dt1.sftidx[s-1]+1
    elseif (dt1.surg_npi[s]!=dt1.surg_npi[s-1]) | (dt1.time_lag[s]> time_lag_thres)
        dt1.sftidx[s] = dt1.sftidx[s-1]+1
    else
        dt1.sftidx[s] = deepcopy(dt1.sftidx[s-1])
    end
    s+=1
end

# 5. Missing value imputation (hot-deck style)

DVlist = ["kdpi","can_age_at_listing","can_bmi", "don_bmi"];

# Impute KDPI
tmpidx5 = findall(ismissing.(dt1.kdpi));
for i in tmpidx5
    dt1.kdpi[i] = mean(dt1.kdpi[(.!ismissing.(dt1.kdpi)).& (dt1.don_male .== dt1.don_male[i]).&(
        dt1.don_age .== dt1.don_age[i]).&(.!ismissing.(dt1.don_bmi)).&(dt1.don_bmi .<= (dt1.don_bmi[i]+3)).&(
            dt1.don_bmi .>= (dt1.don_bmi[i]-3))])
end

# Impute donor BMI (multithreaded)
tmpmisng1 = findall(ismissing.(dt1.don_bmi));
Threads.@threads for i in tmpmisng1
    if sum((dt1.living .== dt1.living[i]) .& (dt1.don_male .== dt1.don_male[i]) .&
            (in.(dt1.don_age,Ref(collect(dt1.don_age[i]-2:dt1.don_age[i]+2)))) .&
                (dt1.don_race_black .== dt1.don_race_black[i]) .& (dt1.don_race_hispanic .== dt1.don_race_hispanic[i]) .&
                        (dt1.don_diab_new .== dt1.don_diab_new[i]))>0
        dt1.don_bmi[i] = sample(collect(skipmissing(dt1.don_bmi[(dt1.living .== dt1.living[i]).&
        (dt1.don_male .== dt1.don_male[i]) .&
        (in.(dt1.don_age,Ref(collect(dt1.don_age[i]-2:dt1.don_age[i]+2)))) .&
            (dt1.don_race_black .== dt1.don_race_black[i]) .&
                (dt1.don_race_hispanic .== dt1.don_race_hispanic[i]) .&
                    (dt1.don_diab_new .== dt1.don_diab_new[i])])))
    elseif sum((dt1.living .== dt1.living[i]).&
        (dt1.don_male .== dt1.don_male[i]) .& (in.(dt1.don_age,Ref(collect(dt1.don_age[i]-2:dt1.don_age[i]+2)))) .&
            (dt1.don_race_black .== dt1.don_race_black[i]) .& (dt1.don_race_hispanic .== dt1.don_race_hispanic[i]))>0
            dt1.don_bmi[i] = sample(collect(skipmissing(dt1.don_bmi[(dt1.living .== dt1.living[i]).&
                (dt1.don_male .== dt1.don_male[i]) .& (in.(dt1.don_age,Ref(collect(dt1.don_age[i]-2:dt1.don_age[i]+2)))) .&
                    (dt1.don_race_black .== dt1.don_race_black[i])])))
    else
        dt1.don_bmi[i] = sample(collect(skipmissing(dt1.don_bmi[(dt1.living .== dt1.living[i]).&
                (dt1.don_male .== dt1.don_male[i]) .&
                    (in.(dt1.don_age,Ref(collect(dt1.don_age[i]-5:dt1.don_age[i]+5))))])))
    end
end

# Impute candidate BMI (multithreaded)
tmpmisng2 = findall(ismissing.(dt1.can_bmi));
Threads.@threads for i in tmpmisng2
    if ismissing(dt1.can_age_at_listing[i])
        if sum((dt1.living .== dt1.living[i]) .& (dt1.can_male .== dt1.can_male[i]) .&
                    (dt1.can_race_black .== dt1.can_race_black[i]) .&
                        (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                            (dt1.can_diab_new .== dt1.can_diab_new[i]) .&
                               (dt1.can_pay_medicaid .== dt1.can_pay_medicaid[i]).&
                               (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                                (dt1.can_hypert .== dt1.can_hypert[i]))>0
            dt1.can_bmi[i] = sample(collect(skipmissing(dt1.can_bmi[(dt1.living .== dt1.living[i]).&
              (dt1.can_male .== dt1.can_male[i]) .& (dt1.can_race_black .== dt1.can_race_black[i]) .&
                    (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                        (dt1.can_diab_new .== dt1.can_diab_new[i]).&
                        (dt1.can_pay_medicaid .== dt1.can_pay_medicaid[i]).&
                        (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                         (dt1.can_hypert .== dt1.can_hypert[i])])))
        elseif sum((dt1.living .== dt1.living[i]).& (dt1.can_male .== dt1.can_male[i]) .&
                (dt1.can_race_black .== dt1.can_race_black[i]) .&
                  (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]).&
                   (dt1.can_hypert .== dt1.can_hypert[i]))>0
                dt1.can_bmi[i] = sample(collect(skipmissing(dt1.can_bmi[(dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .& (dt1.can_race_black .== dt1.can_race_black[i]).&
                    (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]).&
                    (dt1.can_hypert .== dt1.can_hypert[i])])))
        else
            dt1.can_bmi[i] = sample(collect(skipmissing(dt1.can_bmi[(dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]).&
                    (dt1.can_hypert .== dt1.can_hypert[i])])))
        end
    else
        if sum((dt1.living .== dt1.living[i]) .& (dt1.can_male .== dt1.can_male[i]) .& (.!ismissing.(dt1.can_age_at_listing)) .&
            (in.(dt1.can_age_at_listing, Ref(collect(dt1.can_age_at_listing[i]-2:dt1.can_age_at_listing[i]+2)))) .&
                    (dt1.can_race_black .== dt1.can_race_black[i]) .&
                        (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                            (dt1.can_diab_new .== dt1.can_diab_new[i]))>0
            dt1.can_bmi[i] = sample(collect(skipmissing(dt1.can_bmi[(dt1.living .== dt1.living[i]).&
            (dt1.can_male .== dt1.can_male[i]) .& (.!ismissing.(dt1.can_age_at_listing)) .&
            (in.(dt1.can_age_at_listing,Ref(collect(dt1.can_age_at_listing[i]-2:dt1.can_age_at_listing[i]+2)))) .&
                (dt1.can_race_black .== dt1.can_race_black[i]) .&
                    (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                        (dt1.can_diab_new .== dt1.can_diab_new[i])])))
        elseif sum((dt1.living .== dt1.living[i]).&
            (dt1.can_male .== dt1.can_male[i]) .& (.!ismissing.(dt1.can_age_at_listing)) .&
                (in.(dt1.can_age_at_listing,Ref(collect(dt1.can_age_at_listing[i]-2:dt1.can_age_at_listing[i]+2)))) .&
                (dt1.can_race_black .== dt1.can_race_black[i]) .& (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]))>0
                dt1.can_bmi[i] = sample(collect(skipmissing(dt1.can_bmi[(dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .& (.!ismissing.(dt1.can_age_at_listing)) .&
                      (in.(dt1.can_age_at_listing,Ref(collect(dt1.can_age_at_listing[i]-2:dt1.can_age_at_listing[i]+2)))) .&
                        (dt1.can_race_black .== dt1.can_race_black[i])])))
        else
            dt1.can_bmi[i] = sample(collect(skipmissing(dt1.can_bmi[(dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .& (.!ismissing.(dt1.can_age_at_listing)) .&
                        (in.(dt1.can_age_at_listing,Ref(collect(dt1.can_age_at_listing[i]-5:dt1.can_age_at_listing[i]+5))))])))
        end
    end
end

# Impute candidate age (multithreaded) - first pass
tmpmisng3 = findall(ismissing.(dt1.can_age_at_listing));
Threads.@threads for i in tmpmisng3
    if ismissing(dt1.can_bmi[i])
        if sum((dt1.px_id .!= dt1.px_id[i]) .&(dt1.wl_org .== dt1.wl_org[i]) .&(dt1.living .== dt1.living[i]) .& (dt1.can_male .== dt1.can_male[i]) .&
                    (dt1.can_race_black .== dt1.can_race_black[i]) .&
                        (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                            (dt1.can_diab_new .== dt1.can_diab_new[i]) .&
                               (dt1.can_pay_medicaid .== dt1.can_pay_medicaid[i]).&
                               (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                                (dt1.can_hypert .== dt1.can_hypert[i]))>0
            dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.px_id .!= dt1.px_id[i]) .&(dt1.wl_org .== dt1.wl_org[i]) .&
               (dt1.living .== dt1.living[i]).& (dt1.can_male .== dt1.can_male[i]) .& (dt1.can_race_black .== dt1.can_race_black[i]) .&
                    (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                        (dt1.can_diab_new .== dt1.can_diab_new[i]).&
                        (dt1.can_pay_medicaid .== dt1.can_pay_medicaid[i]).&
                        (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                         (dt1.can_hypert .== dt1.can_hypert[i])])))
        elseif sum((dt1.px_id .!= dt1.px_id[i]) .&(dt1.wl_org .== dt1.wl_org[i]) .&(dt1.living .== dt1.living[i]).& (dt1.can_male .== dt1.can_male[i]) .&
                (dt1.can_race_black .== dt1.can_race_black[i]) .&
                  (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]).&
                   (dt1.can_hypert .== dt1.can_hypert[i]))>0
                dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.px_id .!= dt1.px_id[i]) .&(dt1.wl_org .== dt1.wl_org[i]) .&
                  (dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .& (dt1.can_race_black .== dt1.can_race_black[i]).&
                    (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]).&
                    (dt1.can_hypert .== dt1.can_hypert[i])])))
        else
            dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.px_id .!= dt1.px_id[i]) .&(dt1.wl_org .== dt1.wl_org[i]) .&(dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i])])))
        end
    else
        if sum((dt1.px_id .!= dt1.px_id[i]) .&(dt1.wl_org .== dt1.wl_org[i]) .&
              (dt1.living .== dt1.living[i]) .& (dt1.can_male .== dt1.can_male[i]) .&
            (in.(dt1.can_bmi, Ref(collect(dt1.can_bmi[i]-2:dt1.can_bmi[i]+2)))) .&
                    (dt1.can_race_black .== dt1.can_race_black[i]) .&
                        (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                            (dt1.can_diab_new .== dt1.can_diab_new[i]).&
                            (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                             (dt1.can_hypert .== dt1.can_hypert[i]))>0
            dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.px_id .!= dt1.px_id[i]) .&(dt1.wl_org .== dt1.wl_org[i]) .&
              (dt1.living .== dt1.living[i]).&
            (dt1.can_male .== dt1.can_male[i]) .&
            (in.(dt1.can_bmi,Ref(collect(dt1.can_bmi[i]-2:dt1.can_bmi[i]+2)))) .&
                (dt1.can_race_black .== dt1.can_race_black[i]) .&
                    (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                        (dt1.can_diab_new .== dt1.can_diab_new[i]).&
                        (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                         (dt1.can_hypert .== dt1.can_hypert[i])])))
        elseif sum((dt1.px_id .!= dt1.px_id[i]) .&(dt1.wl_org .== dt1.wl_org[i]) .&(dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .&
                (in.(dt1.can_bmi,Ref(collect(dt1.can_bmi[i]-2:dt1.can_bmi[i]+2)))) .&
                (dt1.can_race_black .== dt1.can_race_black[i]) .&
                  (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]).&
                  (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                   (dt1.can_hypert .== dt1.can_hypert[i]))>0
                dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.px_id .!= dt1.px_id[i]) .&(dt1.wl_org .== dt1.wl_org[i]) .&
                  (dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .&
                      (in.(dt1.can_bmi,Ref(collect(dt1.can_bmi[i]-2:dt1.can_bmi[i]+2)))) .&
                        (dt1.can_race_black .== dt1.can_race_black[i]).&
                        (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                         (dt1.can_hypert .== dt1.can_hypert[i])])))
        else
            dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.px_id .!= dt1.px_id[i]) .&(dt1.wl_org .== dt1.wl_org[i]) .&
              (dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .&
                        (in.(dt1.can_bmi,Ref(collect(dt1.can_bmi[i]-5:dt1.can_bmi[i]+5)))).&
                        (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                         (dt1.can_hypert .== dt1.can_hypert[i])])))
        end
    end
end

# Second pass for remaining missing ages
tmpmisng4 = findall(ismissing.(dt1.can_age_at_listing));
for i in tmpmisng4
    if ismissing(dt1.can_bmi[i])
        if sum((dt1.living .== dt1.living[i]) .& (dt1.can_male .== dt1.can_male[i]) .&
                    (dt1.can_race_black .== dt1.can_race_black[i]) .&
                        (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                            (dt1.can_diab_new .== dt1.can_diab_new[i]) .&
                               (dt1.can_pay_medicaid .== dt1.can_pay_medicaid[i]).&
                               (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                                (dt1.can_hypert .== dt1.can_hypert[i]))>0
            dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.living .== dt1.living[i]).&
              (dt1.can_male .== dt1.can_male[i]) .& (dt1.can_race_black .== dt1.can_race_black[i]) .&
                    (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                        (dt1.can_diab_new .== dt1.can_diab_new[i]).&
                        (dt1.can_pay_medicaid .== dt1.can_pay_medicaid[i]).&
                        (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                         (dt1.can_hypert .== dt1.can_hypert[i])])))
        elseif sum((dt1.living .== dt1.living[i]).& (dt1.can_male .== dt1.can_male[i]) .&
                (dt1.can_race_black .== dt1.can_race_black[i]) .&
                  (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]).&
                   (dt1.can_hypert .== dt1.can_hypert[i]))>0
                dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .& (dt1.can_race_black .== dt1.can_race_black[i]).&
                    (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]).&
                    (dt1.can_hypert .== dt1.can_hypert[i])])))
        else
            dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
            (dt1.can_hypert .== dt1.can_hypert[i]).&
                    (dt1.wl_org .== dt1.wl_org[i])])))
        end
    else
        if sum((dt1.px_id .!= dt1.px_id[i]) .&(dt1.living .== dt1.living[i]) .& (dt1.can_male .== dt1.can_male[i]) .&
            (in.(dt1.can_bmi, Ref(collect(dt1.can_bmi[i]-2:dt1.can_bmi[i]+2)))) .&
                    (dt1.can_race_black .== dt1.can_race_black[i]) .&
                        (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                            (dt1.can_diab_new .== dt1.can_diab_new[i]).&
                            (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                             (dt1.can_hypert .== dt1.can_hypert[i]))>0
            dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.px_id .!= dt1.px_id[i]) .&
            (dt1.living .== dt1.living[i]).& (dt1.can_male .== dt1.can_male[i]) .&
            (in.(dt1.can_bmi,Ref(collect(dt1.can_bmi[i]-2:dt1.can_bmi[i]+2)))) .&
                (dt1.can_race_black .== dt1.can_race_black[i]) .&
                    (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                        (dt1.can_diab_new .== dt1.can_diab_new[i]).&
                        (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                         (dt1.can_hypert .== dt1.can_hypert[i])])))
        elseif sum((dt1.px_id .!= dt1.px_id[i]) .&(dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .&
                        (in.(dt1.can_bmi,Ref(collect(dt1.can_bmi[i]-2:dt1.can_bmi[i]+2)))) .&
                            (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                                (dt1.can_hypert .== dt1.can_hypert[i]))>0
                dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.px_id .!= dt1.px_id[i]) .&
                 (dt1.living .== dt1.living[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .&
                      (in.(dt1.can_bmi,Ref(collect(dt1.can_bmi[i]-2:dt1.can_bmi[i]+2)))) .&
                        (dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                         (dt1.can_hypert .== dt1.can_hypert[i])])))
        else
            dt1.can_age_at_listing[i] = sample(collect(skipmissing(dt1.can_age_at_listing[(dt1.px_id .!= dt1.px_id[i]) .&(dt1.can_pay_medicare .== dt1.can_pay_medicare[i]).&
                    (dt1.can_male .== dt1.can_male[i]) .& (dt1.wl_org .== dt1.wl_org[i])])))
        end
    end
end

# Fix BMI outliers (>75)
dt1.can_bmi = collect(dt1.can_bmi);
tmpmisng2 = findall(dt1.can_bmi .>= 75);
for i in tmpmisng2
    if sum((dt1.living .== dt1.living[i]) .& (dt1.can_male .== dt1.can_male[i]) .& (.!ismissing.(dt1.can_age_at_listing)) .&
        (in.(dt1.can_age_at_listing, Ref(collect(dt1.can_age_at_listing[i]-2:dt1.can_age_at_listing[i]+2)))) .&
                (dt1.can_race_black .== dt1.can_race_black[i]) .&
                    (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                        (dt1.can_diab_new .== dt1.can_diab_new[i]))>0
        dt1.can_bmi[i] = sample(collect(skipmissing(dt1.can_bmi[(dt1.living .== dt1.living[i]).&
        (dt1.can_male .== dt1.can_male[i]) .& (.!ismissing.(dt1.can_age_at_listing)) .&
        (in.(dt1.can_age_at_listing,Ref(collect(dt1.can_age_at_listing[i]-2:dt1.can_age_at_listing[i]+2)))) .&
            (dt1.can_race_black .== dt1.can_race_black[i]) .&
                (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]) .&
                    (dt1.can_diab_new .== dt1.can_diab_new[i])])))
    elseif sum((dt1.living .== dt1.living[i]).&
        (dt1.can_male .== dt1.can_male[i]) .& (.!ismissing.(dt1.can_age_at_listing)) .&
            (in.(dt1.can_age_at_listing,Ref(collect(dt1.can_age_at_listing[i]-2:dt1.can_age_at_listing[i]+2)))) .&
            (dt1.can_race_black .== dt1.can_race_black[i]) .& (dt1.can_race_hispanic .== dt1.can_race_hispanic[i]))>0
            dt1.can_bmi[i] = sample(collect(skipmissing(dt1.can_bmi[(dt1.living .== dt1.living[i]).&
                (dt1.can_male .== dt1.can_male[i]) .& (.!ismissing.(dt1.can_age_at_listing)) .&
                  (in.(dt1.can_age_at_listing,Ref(collect(dt1.can_age_at_listing[i]-2:dt1.can_age_at_listing[i]+2)))) .&
                    (dt1.can_race_black .== dt1.can_race_black[i])])))
    else
        dt1.can_bmi[i] = sample(collect(skipmissing(dt1.can_bmi[(dt1.living .== dt1.living[i]).&
                (dt1.can_male .== dt1.can_male[i]) .& (.!ismissing.(dt1.can_age_at_listing)) .&
                    (in.(dt1.can_age_at_listing,Ref(collect(dt1.can_age_at_listing[i]-5:dt1.can_age_at_listing[i]+5))))])))
    end
end

# 6. Living donor information

dflivdon = CSV.read("donor_living.csv", DataFrame);
dfdcddon = CSV.read("donor_deceased.csv", DataFrame);

for i in dflivdon.donor_id[(.!ismissing.(dflivdon.don_diab)).&(dflivdon.don_diab .== "Y")]
    dt1.don_diab_new[(dt1.living.==1) .& (dt1.donor_id .== i)] .= 1
end

for i in dflivdon.donor_id[dflivdon.don_ethnicity_srtr .== "LATINO"]
    dt1.don_race_hispanic[(dt1.living.==1) .& (dt1.donor_id .== i)] .= 1
end

dt1.can_race_hispanic = ifelse.(dt1.can_ethnicity_srtr .== "LATINO",1,0);

dt1.don_race_asian = zeros(Int, nrow(dt1));
Threads.@threads for i in unique(dt1.donor_id)
    tmpdnordf1 = dflivdon.don_race_asian[dflivdon.donor_id.==i]
    tmpdnordf1 = vcat(tmpdnordf1, dfdcddon.don_race_asian[dfdcddon.donor_id.==i])
    dt1.don_race_asian[dt1.donor_id .== i] .= mode(tmpdnordf1)
end

# Fill missing values for living donors
dt1.don_hypert[dt1.living .== 1] = sample(dt1.don_hypert[dt1.living .== 0],sum(dt1.living));
dt1.don_hcv[dt1.living .== 1] = sample(dt1.don_hcv[dt1.living .== 0],sum(dt1.living));
dt1.don_cod_anoxia[dt1.living .== 1] = sample(dt1.don_cod_anoxia[dt1.living .== 0],sum(dt1.living));
dt1.don_cod_cva[dt1.living .== 1] = sample(dt1.don_cod_cva[dt1.living .== 0],sum(dt1.living));
dt1.don_cod_headtrauma[dt1.living .== 1] = sample(dt1.don_cod_headtrauma[dt1.living .== 0],sum(dt1.living));
dt1.don_dcd[dt1.living .== 1] = sample(dt1.don_dcd[dt1.living .== 0],sum(dt1.living));
dt1.kdpi[dt1.living .== 1] .= mean(skipmissing(dt1.kdpi[dt1.living .== 0]));

# 7. Cumulative experience and switch rate

surglst = unique(dt1.surg_npi)
surglst = Int.(surglst);

# Day index for time-based comparisons
dt1.dayidx = Dates.value.(dt1.surgday .- Date(2007, 1, 1));

# Cumulative focal organ experience and total experience
dt1.cumu_focal_exp = Vector{Union{Missing,Int64}}(missing, nrow(dt1));
dt1.cumu_total_exp = Vector{Union{Missing,Int64}}(missing, nrow(dt1));

for j in surglst
    tmpidx = findall(dt1.surg_npi .== j)
    if length(tmpidx) >= 2
        Threads.@threads for i in tmpidx[2:end]
            dt1.cumu_total_exp[i] = sum((dt1.surg_npi .== j) .& (dt1.surgday .< dt1.surgday[i]))
            dt1.cumu_focal_exp[i] = sum((dt1.surg_npi .== j) .&
                (dt1.wl_org .== dt1.wl_org[i]) .& (dt1.surgday .< dt1.surgday[i]))
        end
    end
end

# Cumulative switch count
dt1.cumu_switch = Vector{Union{Missing,Int64}}(missing, nrow(dt1));

for j in surglst
    tmpidx = findall(dt1.surg_npi .== j)
    if length(tmpidx) >= 2
        Threads.@threads for i in tmpidx[2:end]
            prev_switches = dt1.sw1n[(dt1.surg_npi .== j) .& (dt1.surgday .< dt1.surgday[i])]
            if !all(ismissing, prev_switches)
                dt1.cumu_switch[i] = sum(skipmissing(prev_switches))
            end
        end
    end
end

# High focal experience (above median within ±1 day, same organ)
dt1.high_focal_exp = zeros(Int, nrow(dt1));
tmpidx = findall(.!ismissing.(dt1.sw1n));
dt1.organ = string.(dt1.organ);

Threads.@threads for i in tmpidx
    focal_day = dt1.dayidx[i]
    focal_surg = dt1.surg_npi[i]
    focal_val = dt1.cumu_focal_exp[i]
    focal_org = dt1.organ[i]

    if !ismissing(focal_val)
        # Select other surgeons within ±1 day, same organ
        mask = (abs.(dt1.dayidx .- focal_day) .<= 1) .&
               (dt1.surg_npi .!= focal_surg) .&
               (dt1.organ .== focal_org)

        if sum(mask) > 0 && !all(ismissing, dt1.cumu_focal_exp[mask])
            dt1.high_focal_exp[i] = (focal_val >= median(skipmissing(dt1.cumu_focal_exp[mask]))) ? 1 : 0
        end
    end
end

# High switch rate (above median within ±1 day)
dt1.high_switch_rate = zeros(Int, nrow(dt1));

Threads.@threads for i in tmpidx
    focal_day = dt1.dayidx[i]
    focal_surg = dt1.surg_npi[i]
    focal_val = dt1.cumu_switch[i]

    if !ismissing(focal_val)
        # Select other surgeons within ±1 day
        mask = (abs.(dt1.dayidx .- focal_day) .<= 1) .& (dt1.surg_npi .!= focal_surg)

        if sum(mask) > 0 && !all(ismissing, dt1.cumu_switch[mask])
            dt1.high_switch_rate[i] = (focal_val >= median(skipmissing(dt1.cumu_switch[mask]))) ? 1 : 0
        end
    end
end

# 8. Surgeon classification

surgdf = DataFrame(surgid = collect(keys(countmap(dt1.surg_npi))),
                numcase = collect(values(countmap(dt1.surg_npi))));
mainsurg = surgdf.surgid[surgdf.numcase .>=50];
mainctr = unique(dt1.center[dt1.surg_npi .∈ [mainsurg]]);

# Organ shares per surgeon
surgdf.total_num_li = [sum((dt1.surg_npi .== x).&(dt1.organ .== "LI")) for x in surgdf.surgid];
surgdf.total_num_ki = [sum((dt1.surg_npi .== x).&(dt1.organ .== "KI")) for x in surgdf.surgid];
surgdf.total_num_kp = [sum((dt1.surg_npi .== x).&(dt1.organ .== "KP")) for x in surgdf.surgid];
surgdf.total_num_pa = [sum((dt1.surg_npi .== x).&(dt1.organ .== "PA")) for x in surgdf.surgid];
surgdf.total_num_in = [sum((dt1.surg_npi .== x).&(dt1.organ .== "IN")) for x in surgdf.surgid];

surgdf.perc_li = surgdf.total_num_li ./ surgdf.numcase;
surgdf.perc_ki = surgdf.total_num_ki ./ surgdf.numcase;
surgdf.perc_kp = surgdf.total_num_kp ./ surgdf.numcase;
surgdf.perc_pa = surgdf.total_num_pa ./ surgdf.numcase;
surgdf.perc_in = surgdf.total_num_in ./ surgdf.numcase;

# Switch rate calculation
surgdf.total_num_sw = [sum((dt1.surg_npi .== x).&(.!ismissing.(dt1.sw1n)).&(dt1.sw1n .== 1)) for x in surgdf.surgid];
surgdf.perc_sw = surgdf.total_num_sw ./ surgdf.numcase;

# Surgeon HHI and type classification
surgdf.hhi = [sum(row.perc_li^2 + row.perc_ki^2 +row.perc_kp^2 +row.perc_pa^2 +row.perc_in^2) for row in eachrow(surgdf)];

function surg_type_class(ki_share, li_share, hhi_val, res_val; threshold=0.3)
    if ki_share == 1
        return "ki-only"
    elseif li_share == 1
        return "li-only"
    elseif ki_share > 0.9
        return "ki-dom"
    elseif li_share > 0.9
        return "li-dom"
    elseif (ki_share > 0.5)&(li_share > 0.2)&(ki_share-li_share>0.34)& (res_val<0.1)
        return "ki-dom"
    elseif (li_share-ki_share>0.2)& (res_val<0.1)
         return "li-dom"
    elseif (abs(li_share-ki_share)<0.1)& (res_val<0.1)
         return "balanced"
    elseif (hhi_val <= 0.52)& (res_val<0.1)
        return "balanced"
    else
        return "notyet"
    end
end

surgdf.surgtype = [surg_type_class(row.perc_ki, row.perc_li, row.hhi, sum([row.perc_pa,row.perc_kp, row.perc_in])) for row in eachrow(surgdf)];
surgdf.surgtype[surgdf.numcase.<50] .= "minor";

# Manual classification for remaining
CSV.write("surgdf_tmp1.csv",surgdf[(surgdf.surgtype .== "notyet").&(surgdf.numcase.>=50),:]);
tmp1surg = CSV.read("surgdf_tmp1.csv", DataFrame);
for i in tmp1surg.surgid
    surgdf.surgtype[surgdf.surgid.==i] .= tmp1surg.typ1[tmp1surg.surgid.==i][1]
end

# 9. Center classification

ctrdf = DataFrame(centerid = collect(keys(countmap(dt1.center))),
                numcase = collect(values(countmap(dt1.center))));
ctrdf.centername = [dt1.newctr[dt1.center.== c][1] for c in ctrdf.centerid];
sort!(ctrdf, [:numcase],rev = [:true]);

ctrdf.uniqueorgan = [length(unique(dt1.wl_org[dt1.center .== c])) for c in ctrdf.centerid];
ctrdf.uniq_surg_num = [length(unique(dt1.surg_npi[dt1.center .== c])) for c in ctrdf.centerid];
ctrdf.ki_share = [sum((dt1.center.==c).&(dt1.organ.== "KI"))/sum(dt1.center.==c) for c in ctrdf.centerid];
ctrdf.li_share = [sum((dt1.center.==c).&(dt1.organ.== "LI"))/sum(dt1.center.==c) for c in ctrdf.centerid];
ctrdf.pa_share = [sum((dt1.center.==c).&(dt1.organ.== "PA"))/sum(dt1.center.==c) for c in ctrdf.centerid];
ctrdf.kp_share = [sum((dt1.center.==c).&(dt1.organ.== "KP"))/sum(dt1.center.==c) for c in ctrdf.centerid];
ctrdf.in_share = [sum((dt1.center.==c).&(dt1.organ.== "IN"))/sum(dt1.center.==c) for c in ctrdf.centerid];
ctrdf.maxshare = [maximum(Matrix(ctrdf[ctrdf.centerid.==c,4:8])) for c in ctrdf.centerid];
ctrdf.sw_share = [sum((dt1.center.==c).&(.!ismissing.(dt1.sw1n)).&(dt1.sw1n .== 1))/sum(dt1.center.==c) for c in ctrdf.centerid];

ctrdf.ki_vol = [sum((dt1.center.==c).&(dt1.organ.== "KI")) for c in ctrdf.centerid];
ctrdf.li_vol = [sum((dt1.center.==c).&(dt1.organ.== "LI")) for c in ctrdf.centerid];
ctrdf.pa_vol = [sum((dt1.center.==c).&(dt1.organ.== "PA")) for c in ctrdf.centerid];
ctrdf.kp_vol = [sum((dt1.center.==c).&(dt1.organ.== "KP")) for c in ctrdf.centerid];
ctrdf.in_vol = [sum((dt1.center.==c).&(dt1.organ.== "IN")) for c in ctrdf.centerid];

function classify_center(ki_share, li_share; threshold=0.3)
    if ki_share == 1
        return "ki-only"
    elseif li_share == 1
        return "li-only"
    elseif ki_share > 0.8
        return "ki-dom"
    elseif li_share > 0.8
        return "li-dom"
    else
        return "mixed"
    end
end

ctrdf.centertype = [classify_center(row.ki_share, row.li_share) for row in eachrow(ctrdf)];

# 10. Output files

CSV.write("dt1_prep.csv", dt1);
CSV.write("ctrdf.csv", ctrdf);
CSV.write("surgdf.csv", surgdf);

println("Final cleaning complete. Output files: dt1_prep.csv, ctrdf.csv, surgdf.csv")
