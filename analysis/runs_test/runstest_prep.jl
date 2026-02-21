# set the working directory
cd("~/data")

# install and use the packages needed
using Printf, Pkg, HDF5, DataFrames, Dates, DelimitedFiles, CSV, JLD2, FileIO
using BrowseTables, Tables, JDF,Plots, DataStructures, Arrow
using LinearAlgebra, Statistics, StatsBase, Suppressor,Random,Distributions, HypothesisTests


# load the data saved from prep2.jl
dt1 = CSV.read("dt1_prep.csv", DataFrame);
surgdf = CSV.read("surgdf.csv", DataFrame);
surglst = unique(dt1.surg_npi)
surglst = Int.(surglst);

mainsurg = surgdf.surgid[surgdf.numcase .>=50];



dfsft = DataFrame(sftidx = collect(keys(countmap(dt1.sftidx))),
                numcase = collect(values(countmap(dt1.sftidx)))
);
dfsft.surg_npi .=0;

for j in surglst
    dfsft.surg_npi[in.(dfsft.sftidx, Ref(unique(dt1.sftidx[dt1.surg_npi.==j])))] .= j
end
sort!(dfsft,["surg_npi","sftidx"]);


dfsft = dfsft[dfsft.surg_npi .∈ [mainsurg],:];


### runs test functions ###

# Function to perform runs test
function runs_test_binary(sequence::Vector{Int})
    # Ensure the sequence is binary
    if length(unique(sequence)) > 2
        error("Runs test works only with binary sequences.")
    end

    n1 = count(x -> x == 1, sequence)  # Number of 1s
    n2 = count(x -> x == 0, sequence)  # Number of 0s

    if n1 == 0 || n2 == 0
        error("Sequence must contain at least one of each type.")
    end

    # Count the number of runs
    R = 1
    for i in 2:length(sequence)
        if sequence[i] != sequence[i - 1]
            R += 1
        end
    end

    # Calculate expected runs and standard deviation
    E_R = (2 * n1 * n2) / (n1 + n2) + 1
    SD_R = sqrt((2 * n1 * n2 * (2 * n1 * n2 - n1 - n2)) / ((n1 + n2)^2 * (n1 + n2 - 1)))

    # Compute Z-score
    Z = (R - E_R) / SD_R

    # Two-tailed p-value
    p_value = 2 * (1 - cdf(Normal(0, 1), abs(Z)))

    #return R, E_R, SD_R, Z, p_value
    return p_value
end

# runs test for numerical values
function runs_test_num(x::AbstractVector{<:Real}; use_median::Bool = false)
    n = length(x)
    if n < 2
        error("Need at least 2 observations for a runs test.")
    end

    # Choose the cutoff (mean or median)
    cutoff = use_median ? median(x) : mean(x)

    # Convert each observation to boolean: above cutoff => true, else => false
    flags = x .> cutoff

    # Edge case: if all are identical to the cutoff or if no variation:
    n_true = count(flags)
    n_false = n - n_true
    if n_true == 0 || n_false == 0
        # All observations are on the same side => there's only 1 run
        # The test statistic is undefined in a degenerate case
        return (1, NaN, NaN)  # or throw an error
    end

    # Count the number of runs
    runs = 1
    for i in 2:n
        if flags[i] != flags[i-1]
            runs += 1
        end
    end

    # Expected number of runs:
    # E(R) = 1 + 2*n1*n2 / (n1 + n2)
    e_runs = 1 + (2 * n_true * n_false) / n

    # Variance of runs (for large n):
    # Var(R) = (2*n1*n2*(2*n1*n2 - n1 - n2)) / [ (n^2)*(n - 1) ]
    numerator   = 2 * n_true * n_false * (2*n_true*n_false - n_true - n_false)
    denominator = (n^2) * (n - 1)
    var_runs = numerator / denominator

    # z-score
    z = (runs - e_runs) / sqrt(var_runs)

    # Two-sided p-value from z
    p = 2 * (1 - cdf(Normal(0, 1), abs(z)))

    return p
end


### calculate the p-values by applying runs tests to each surgeon-working-cluster, and then group them using histograms ###
# set up the size of bins
min_vec_len = 5;
bin_edges = 0:0.05:1;

# this subset of the main dataset dt1 contains the same observations as in STATA regression analyses
tmpsdt = dt1[(dt1.surg_npi .∈ [mainsurg]).&(.!ismissing.(dt1.sw1n)),:]


# donor gender #

dfsft.pval_rt_male = Vector{Union{Missing,Float64}}(missing, nrow(dfsft));
unique(tmpsdt.don_male)
tmpsdt.don_male = Int.(tmpsdt.don_male);
Threads.@threads  for j in 1:nrow(dfsft)
    if (dfsft.numcase[j]>=min_vec_len)  & (length(unique(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_male]))>1)
        dfsft.pval_rt_male[j] = runs_test_binary(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_male])
    end
end


# donor blood type #

# blood type A
dfsft.pval_rt_bldA = Vector{Union{Missing,Float64}}(missing, nrow(dfsft));
unique(tmpsdt.don_bld_a)
tmpsdt.don_bld_a = Int.(tmpsdt.don_bld_a);
Threads.@threads  for j in 1:nrow(dfsft)
    if (dfsft.numcase[j]>=min_vec_len)  & (length(unique(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_bld_a]))>1)
        dfsft.pval_rt_bldA[j] = runs_test_binary(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_bld_a])
    end
end


# blood type B
dfsft.pval_rt_bldB = Vector{Union{Missing,Float64}}(missing, nrow(dfsft));
unique(tmpsdt.don_bld_b)
tmpsdt.don_bld_b = Int.(tmpsdt.don_bld_b);
Threads.@threads  for j in 1:nrow(dfsft)
    if (dfsft.numcase[j]>=min_vec_len)  & (length(unique(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_bld_b]))>1)
        dfsft.pval_rt_bldB[j] = runs_test_binary(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_bld_b])
    end
end


# blood type O
dfsft.pval_rt_bldO = Vector{Union{Missing,Float64}}(missing, nrow(dfsft));
unique(tmpsdt.don_bld_o)
tmpsdt.don_bld_o = Int.(tmpsdt.don_bld_o);
Threads.@threads  for j in 1:nrow(dfsft)
    if (dfsft.numcase[j]>=min_vec_len)  & (length(unique(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_bld_o]))>1)
        dfsft.pval_rt_bldO[j] = runs_test_binary(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_bld_o])
    end
end



# donor race #
# don_race_black
dfsft.pval_rt_raceblack = Vector{Union{Missing,Float64}}(missing, nrow(dfsft));
unique(tmpsdt.don_race_black)
tmpsdt.don_race_black = Int.(tmpsdt.don_race_black);
Threads.@threads  for j in 1:nrow(dfsft)
    if (dfsft.numcase[j]>=min_vec_len)  & (length(unique(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_race_black]))>1)
        dfsft.pval_rt_raceblack[j] = runs_test_binary(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_race_black])
    end
end

# don_race_hispanic

dfsft.pval_rt_racehisp = Vector{Union{Missing,Float64}}(missing, nrow(dfsft));
unique(tmpsdt.don_race_hispanic)
Threads.@threads  for j in 1:nrow(dfsft)
    if (dfsft.numcase[j]>=min_vec_len)  & (length(unique(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_race_hispanic]))>1)
        dfsft.pval_rt_racehisp[j] = runs_test_binary(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_race_hispanic])
    end
end


# donor age #

unique(tmpsdt.don_age)
tmpsdt.don_age = Int.(tmpsdt.don_age);

dfsft.pval_rt_age = Vector{Union{Missing,Float64}}(missing, nrow(dfsft));
Threads.@threads  for j in 1:nrow(dfsft)
    if (dfsft.numcase[j]>=min_vec_len)  & (length(unique(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_age]))>1)
        dfsft.pval_rt_age[j] = runs_test_num(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_age])
    end
end


# donor BMI #

tmpsdt.don_bmi = float.(tmpsdt.don_bmi);
dfsft.pval_rt_bmi = Vector{Union{Missing,Float64}}(missing, nrow(dfsft));
Threads.@threads  for j in 1:nrow(dfsft)
    if (dfsft.numcase[j]>=min_vec_len)  & (length(unique(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_bmi]))>1)
        dfsft.pval_rt_bmi[j] = runs_test_num(tmpsdt[tmpsdt.sftidx.==dfsft.sftidx[j], :don_bmi])
    end
end

# use R code plot_runstest.R to plot the histograms of these p-values of runs tests
# export the data for plot
CSV.write("runs_test_df.csv",dfsft);
