# set the working directory
cd("~/data")

# install and use the packages needed
using Printf, Pkg, HDF5, DataFrames, Dates, DelimitedFiles, CSV, JLD2, FileIO
using BrowseTables, Tables, JDF,Plots, DataStructures, Arrow
using LinearAlgebra, Statistics, StatsBase, Suppressor,Random,Distributions, HypothesisTests


### this code is for exploring and inferring different centers' on-call scheduling models of surgeons ###
# this part is related to Discussion section in main text and Supplementary Section C

# load main dataset dt1 from dt1_prep.csv, which is obtained by prep2.jl
dt1 = CSV.read("dt1_prep.csv", DataFrame);

# load the center and surgeon dataframes, which are generated in prep2.jl
ctrdf = CSV.read("ctrdf.csv", DataFrame);
surgdf = CSV.read("surgdf.csv", DataFrame);
mainsurg = surgdf.surgid[surgdf.numcase .>=50];

# subset for main surgeons with valid switch data
tmpsdt = dt1[(dt1.surg_npi .∈ [mainsurg]).&(.!ismissing.(dt1.sw1n)),:];


# center on-call scheduling patterns, explore the centers surgeons status

# compute surgeon scheduling patterns for each center in ctrdf
ctrdf.mixed_surg_perc = Vector{Union{Missing,Float64}}(ctrdf.mixed_surg_perc);
ctrdf.mixed_surg_perc .= missing;
Threads.@threads for i in 1:nrow(ctrdf)
    ctrn1 = ctrdf.centername[i]
    dfsurgm = combine(groupby(dt1[dt1.newctr .== ctrn1,:], :biweekidx)) do subdf
        surgeons = unique(subdf.surg_npi)
        (; num_surgeons = length(surgeons))
    end
    dfsurgm = dfsurgm[dfsurgm.biweekidx .>= 12,:]
    dfsurgm.totalcasenum = Vector{Int}(undef, nrow(dfsurgm))
    dfsurgm.allsurg = Vector{Vector{Int}}(undef, nrow(dfsurgm))
    dfsurgm.allsurgty = Vector{Vector{String}}(undef, nrow(dfsurgm))
    dfsurgm.numorgan = Vector{Vector{Int}}(undef, nrow(dfsurgm))
    dfsurgm.uniq_orgty = Vector{Vector{Int}}(undef, nrow(dfsurgm))
    dfsurgm.surg_uniq_org = Vector{Vector{String}}(undef, nrow(dfsurgm))
    for i in 1:nrow(dfsurgm)
        dfsurgm.totalcasenum[i] = sum((dt1.newctr .== ctrn1).&(dt1.biweekidx.==dfsurgm.biweekidx[i]))
        dfsurgm.allsurg[i] = unique(dt1.surg_npi[(dt1.newctr .== ctrn1).&(dt1.biweekidx.==dfsurgm.biweekidx[i])])
        dfsurgm.allsurgty[i] =[surgdf.surgtype[surgdf.surgid.==j][1] for j in dfsurgm.allsurg[i]]
        dfsurgm.numorgan[i] = [sum((dt1.newctr .== ctrn1).&(dt1.biweekidx.==dfsurgm.biweekidx[i]).&(dt1.surg_npi.==j)) for j in dfsurgm.allsurg[i]]
        dfsurgm.uniq_orgty[i] = [length(unique(dt1.wl_org[(dt1.newctr .== ctrn1).&(dt1.biweekidx.==dfsurgm.biweekidx[i]).&(dt1.surg_npi.==j)])) for j in dfsurgm.allsurg[i]]
        dfsurgm.surg_uniq_org[i] = dfsurgm.allsurgty[i] .* "-" .* string.(dfsurgm.uniq_orgty[i])
    end
    dfsurgm = dfsurgm[dfsurgm.totalcasenum .>= 5,:]
    tmpcnt_mix = count(x -> x ∈ ("mixed-1","mixed-2","mixed-3","mixed-4","mixed-5"), Iterators.flatten(dfsurgm[!, :surg_uniq_org]))
    if (nrow(dfsurgm)>0) & (tmpcnt_mix>=20)
        ctrdf.mixed_surg_perc[i] = count(==( "mixed-1"), Iterators.flatten(dfsurgm[!, :surg_uniq_org]))/tmpcnt_mix
    end
    ctrdf.only_surg_perc[i] = count(row -> all(x -> x ∈ ["ki-only","li-only"], row.allsurgty), eachrow(dfsurgm))/sum(dfsurgm.num_surgeons)
end

# focus on multi-specialty centers
ctrdfmix = deepcopy(ctrdf[(ctrdf.centertype .∉ [["li-only","ki-only"]]).&(.!ismissing.(ctrdf.mixed_surg_perc)),:]);


### Centers in the top quartile of this ratio are classified as dedicated; those in the bottom quartile as flexible. ###

# To validate we compare observed switching rates and 1-year post-tx mortality rates
# these results are included in the "Discussion" section of main text and Appendix Section C Surgeon Scheduling in Transplant Centers

qrtl25 = round(quantile(ctrdfmix.mixed_surg_perc,.25),digits=4)
qrtl75 = round(quantile(ctrdfmix.mixed_surg_perc,.75),digits=4)

println("for centers < 25 quantile $qrtl25 (i.e., less mixed-1, less dedicated, more flexible) : the average switching rate is: ",
    round(mean(Int.(tmpsdt.sw1n[tmpsdt.newctr .∈ [ctrdfmix.centername[(ctrdfmix.mixed_surg_perc.<qrtl25)]]])),digits=4),
    " and the average 1-yr mortality rate is: ",
    round(mean(Int.(tmpsdt.can_1yr_die[tmpsdt.newctr .∈ [ctrdfmix.centername[(ctrdfmix.mixed_surg_perc.<qrtl25)]]])),digits=4)
);

println("for centers >75 quantile $qrtl75 (i.e., more mixed-1, more dedicated, less flexible) : the average switching rate is: ",
    round(mean(Int.(tmpsdt.sw1n[tmpsdt.newctr .∈ [ctrdfmix.centername[(ctrdfmix.mixed_surg_perc.>qrtl75)]]])),digits=4),
    " and the average 1-yr mortality rate is: ",
    round(mean(Int.(tmpsdt.can_1yr_die[tmpsdt.newctr .∈ [ctrdfmix.centername[(ctrdfmix.mixed_surg_perc.>qrtl75)]]])),digits=4)
);

# two-tailed two-sample t-tests
UnequalVarianceTTest(Int.(tmpsdt.sw1n[tmpsdt.newctr .∈ [ctrdfmix.centername[(ctrdfmix.mixed_surg_perc.<qrtl25)]]]),
                            Int.(tmpsdt.sw1n[tmpsdt.newctr .∈ [ctrdfmix.centername[(ctrdfmix.mixed_surg_perc.>qrtl75)]]])
)

UnequalVarianceTTest(Int.(tmpsdt.can_1yr_die[tmpsdt.newctr .∈ [ctrdfmix.centername[(ctrdfmix.mixed_surg_perc.<qrtl25)]]]),
                            Int.(tmpsdt.can_1yr_die[tmpsdt.newctr .∈ [ctrdfmix.centername[(ctrdfmix.mixed_surg_perc.>qrtl75)]]])
)
