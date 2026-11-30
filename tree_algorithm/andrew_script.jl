#####################################################################################################################
# This script contains the data from string_distance.R and covariates.R scripts.  We grab the information           #
# From the scripts and separate them into modeling components based on the bdm.jl script.  Then,                    #
# we utilize Michael's model from the bdm.jl script.  Finally, we calculate the posterior statistics and visualize  #
# the trace plots.                                                                                                  #
#####################################################################################################################

begin
    using CSV, DataFrames
    using JLD2, LinearAlgebra, XLSX
    using Dates, ProgressBars 
    using Random, Statistics, Distributions, SparseArrays, StatsBase
    using MCMCChains, MCMCDiagnosticTools
    using StatsPlots
    using Distances
    using BSplineKit
end

#cd("/Volumes/Lexar/Likun/Bayesian Dyadic") #for mac
cd("C:/Users/User/OneDrive - University of Missouri/Andrew's Work/Likun/Bayesian Dyadic") #for windows


time_data = CSV.File("./time_data_for_modeling.csv") |> DataFrame

cov_df = CSV.File("./cov_data_nodt.csv") |> DataFrame 

#cov_df = CSV.File("./cov_data_nodt_tot.csv") |> DataFrame # Total distance to freshwater

y = select(cov_df, :string_diff)

y = Vector(y[!, 1])

X = select(cov_df, Not(:Column1, :string_diff, :ds))
#Cols(:long_diff, :lat_diff, :elev_diff, :long_lat_int_sq, :cat_math_diff)
X = Matrix(X)

# add a column of ones for the intercept
#X = hcat(ones(size(X, 1)), X)


dsij = select(cov_df, :ds)
dsij = Vector(dsij[!, 1])


k = 4
breaks = quantile(dsij, range(0, 1, length = 6)) # min, max, and four interior knots
B = BSplineBasis(BSplineOrder(k), breaks)
S_dsij = collocation_matrix(B, dsij, Matrix{Float64})[:, 2:end]

df_s = DataFrame(S_dsij, ["spline $i" for i in 1:size(S_dsij)[2]])

CSV.write("./spline_coef_for_plot.csv", df_s)



X = hcat([S_dsij X])


H = CSV.File("./h_nodt.csv") |> DataFrame
H = H[:,2:end]

H = Matrix(H)

K = CSV.File("./k_nodt.csv") |> DataFrame

K = K[:,2:end] 

K = Matrix(K)


# Assuming time_data is a DataFrame with columns: "Node Long" and "Node Lat"
n = 415

phi_list = 1:10:(4828.003/3) # Range of phi values.  Find the maximum distance.  Figure out the right step size

R = ones(Float64, n, n, length(phi_list))  # Initialize 3D array with ones

# Loop through phi values
for (k, p) in enumerate(phi_list)
    for i in 1:(n-1)
        lon1 = time_data[i, "longitude"]
        lat1 = time_data[i, "latitude"]
        for j in (i+1):n
            lon2 = time_data[j, "longitude"]
            lat2 = time_data[j, "latitude"]

            # Haversine distance in kilometers
            dist_km = haversine((lat1, lon1), (lat2, lon2))

            r_val = exp(-dist_km / p)
            R[i, j, k] = r_val
            R[j, i, k] = r_val  # Symmetric
        end
    end
    R[:, :, k] += I * 0.0001 
end


# --- Run the model --- #

include("./bdm.jl")
#include("./no_theta.jl")

out = mcmc_both(y, X, H, K, phi_list, R, 20000, dsij) #, dtij,

#out = mcmc_no_theta(y, X, K, phi_list, R, 10000, dsij) #, dtij,


###
### Construct Dictionary
###

out = load("MCMCoutput.jld2")


outDict = Dict("beta" => out["betaSave"], 
                "theta" => out["thetaSave"], 
                "eta" => out["etaSave"], 
                "s2_y" => out["s2_ySave"], 
                "s2_eta" => out["s2_etaSave"], 
                "s2_theta" => out["s2_thetaSave"], 
                "gamma" => out["gammaSave"], 
                "phi" => out["phiSave"]
)

# check correlation of Betas

beta_mat = outDict["beta"][:, 18000:20000] |> Matrix

cor(beta_mat')


###
### Compute Posterior Means
###

etaMeans = mean(outDict["eta"], dims = 2)
thetaMeans = mean(outDict["theta"], dims = 2)
betaMeans = mean(outDict["beta"], dims = 2)
s2_yMean = mean(outDict["s2_y"])
s2_etaMean = mean(outDict["s2_eta"])
s2_thetaMean = mean(outDict["s2_theta"])
gammaMean = mean(outDict["gamma"], dims = 2)
phiMean = mean(outDict["phi"])


# save a copy of the beta means for potential surface

betas = outDict["beta"]
betas = betas[:, 17999:20000]
betaMeans_r = mean(betas, dims = 2) 
beta_lower = mapslices(x -> quantile(x, 0.025), betas; dims=2)
beta_upper = mapslices(x -> quantile(x, 0.975), betas; dims=2)
betaMeans_r = DataFrame(betaMeans_r = vec(betaMeans_r))

CSV.write("./betameans_r.csv", betaMeans_r)


intercept_idx = 1
spline_indices = 2:8
selected_rows = vcat(intercept_idx, spline_indices)

betas_subset = betas[selected_rows, :]  # Now size is (8 x 2002)

# 1. Create a smooth grid of distances
d_grid = range(extrema(dsij)..., length=200)

# 2. Build the B-spline basis on the grid (dropping the first column)
B_grid = collocation_matrix(B, d_grid, Matrix{Float64})[:, 2:end]

# 3. Create the grid design matrix: [1, B_grid] (Size: 200 x 8)
X_grid = hcat(ones(length(d_grid)), B_grid)

# 4. Multiply matching dimensions: (200 x 8) * (8 x 2002) = (200 x 2002)
curve_draws = X_grid * betas_subset

# 5. Calculate posterior mean and 95% credible intervals
curve_mean = vec(mean(curve_draws, dims=2))
curve_lower = [quantile(row, 0.025) for row in eachrow(curve_draws)]
curve_upper = [quantile(row, 0.975) for row in eachrow(curve_draws)]

# 6. Plot the fitted curve
plot(
    d_grid .* 4613.841, 
    curve_mean, 
    label="Fitted Curve", 
    lw=2, 
    xlabel="Distance (in kilometers)",
    ylabel="Expected Dissimilarity", 
    color=:blue
)
savefig(
    plot!(d_grid .* 4613.841, curve_upper, fillrange=curve_lower, alpha=0.3, 
      label="95% Credible Band", color=:blue),
      "./spline_visual.pdf"
)

###
### Construct Chains
###

println("Plotting trace plots.")

nBurn = Int(1000)
k = 20000

etaChs = Chains(permutedims(outDict["eta"], [2, 1]))
betaChs = Chains(permutedims(outDict["beta"], [2, 1]))
thetaChs = Chains(permutedims(outDict["theta"], [2, 1]))
gammaChs = Chains(permutedims(outDict["gamma"], [2, 1]))
s2_yCh = Chains(outDict["s2_y"])
s2_etaCh = Chains(outDict["s2_eta"])
s2_thetaCh = Chains(outDict["s2_theta"])
phiCh = Chains(outDict["phi"])

# specifically for visualization
etaChsPlot = Chains(permutedims(outDict["eta"][1:10, nBurn:k], [2, 1]), ["η"*string(i) for i in 1:10])
thetaChsPlot = Chains(permutedims(outDict["theta"][1:10, nBurn:k], [2, 1]), ["θ"*string(i) for i in 1:10])
betaChsPlot = Chains(permutedims(outDict["beta"][:, nBurn:k], [2, 1]), ["β"*string(i) for i in 1:(size(outDict["beta"])[1])])
gammaChsPlot = Chains(permutedims(outDict["gamma"][:, nBurn:k], [2, 1]), ["γ"*string(i) for i in 1:1])
s2_yChPlot = Chains(outDict["s2_y"][nBurn:k], ["σ²(y)"])
s2_etaChPlot = Chains(outDict["s2_eta"][nBurn:k], ["σ²(η)"])
s2_thetaChPlot = Chains(outDict["s2_theta"][nBurn:k], ["σ²(θ)"])
phiChPlot = Chains(outDict["phi"][nBurn:k], ["ϕ"])

###
### Plot Traces
###

savefig(Plots.plot(etaChsPlot), "etaChs.pdf")
savefig(Plots.plot(thetaChsPlot), "thetaChs.pdf")
savefig(Plots.plot(betaChsPlot), "betaChs.pdf")
savefig(Plots.plot(s2_yChPlot), "s2_yCh.pdf")
savefig(Plots.plot(s2_etaChPlot), "s2_etaCh.pdf")
savefig(Plots.plot(s2_thetaChPlot), "s2_thetaCh.pdf")
savefig(Plots.plot(gammaChsPlot), "gammaChs.pdf")
savefig(Plots.plot(phiChPlot), "phichs.pdf")



###
### Krieging Data
###

#nMCMC = 15001:20000

eta = outDict["eta"]
phi = outDict["phi"]


orig_points = select(time_data, Cols(:long_sc, :lat_sc)) |> Matrix #original points on the scaled scale

krieg = CSV.File("./for_krieg.csv") |> DataFrame

x_new = select(krieg, Cols(:long_sc, :lat_sc)) |> Matrix




function cov_exp(X1::Matrix, X2::Matrix, phi::Float64)
    n1, n2 = size(X1, 1), size(X2, 1)
    C = Matrix{Float64}(undef, n1, n2)
    for i in 1:n1
        for j in 1:n2
            dist = haversine((X1[i,1], X1[i,2]), (X2[j,1], X2[j,2]))
            C[i,j] = exp(-dist / phi)
        end
    end
    return C
end

m = size(x_new, 1)
n = size(orig_points, 1)
nphi = size(R, 3)

eta_pred = zeros(m, nphi)

for k in 1:nphi
    phi_k = phi_list[k]
    eta_k = eta[:, k]  # your MCMC posterior sample for this phi
    R_orig = R[:, :, k]
    R_neworig = cov_exp(x_new, orig_points, phi_k)
    
    # Kriging using Cholesky for stability
    L = cholesky(R_orig)
    eta_pred[:, k] = R_neworig * (L \ (L' \ eta_k))
end

eta_mean = mean(eta_pred, dims=2)
eta_lower = mapslices(x -> quantile(x, 0.025), eta_pred; dims=2)
eta_upper = mapslices(x -> quantile(x, 0.975), eta_pred; dims=2)


etaDF = DataFrame(
    x = x_new[:,1],
    y = x_new[:, 2],
    z = vec(eta_mean)
)

CSV.write("./etaDF.csv", etaDF)


###########################################################################################################

# DIC

function calculate_DIC(outDict, y, X, K, ds)
    # Extract posterior chains
    beta_chain = outDict["beta"]   # p x nMCMC
    eta_chain  = outDict["eta"]    # s x nMCMC
    s2_y_chain = outDict["s2_y"]   # nMCMC
    gamma_chain = outDict["gamma"] # 1 x nMCMC (or vector)
    theta_chain = outDict["theta"]
    
    nMCMC = length(s2_y_chain)
    N = length(y)
    
    devs = zeros(nMCMC)
    
    # 1. Calculate Deviance for each MCMC iteration -> yields posterior mean deviance (D_bar)
    for k in 1:nMCMC
        beta_k = beta_chain[:, k]
        eta_k = eta_chain[:, k]
        s2_y_k = s2_y_chain[k]
        gamma_k = gamma_chain[1, k] # adjust if gamma is a flat vector
        theta_k = theta_chain[:, k]
        
        # Reconstruct weights and covariance matrix for this iteration
        weights_k = exp.(-gamma_k .* ds)
        Sig_y_k = Diagonal(ones(N) ./ weights_k)
        
        # Mean vector for the multivariate normal likelihood
        mu_k = vec(
            X * beta_k + K * eta_k + H * theta_k
        )
        
        # Compute -2 * log-likelihood
        dist_k = MvNormal(mu_k, Hermitian(s2_y_k * Sig_y_k))
        devs[k] = -2 * logpdf(dist_k, y)
    end
    
    D_bar = mean(devs)
    
    # 2. Calculate Deviance at the Posterior Mean of the parameters -> D(theta_hat)
    beta_hat = mean(beta_chain, dims=2) |> vec
    eta_hat  = mean(eta_chain, dims=2) |> vec
    theta_hat = mean(theta_chain, dims = 2) |> vec
    s2_y_hat = mean(s2_y_chain)
    gamma_hat = mean(gamma_chain)
    
    weights_hat = exp.(-gamma_hat .* ds)
    Sig_y_hat = Diagonal(ones(N) ./ weights_hat)
    mu_hat = vec(
        X * beta_hat + K * eta_hat + H * theta_hat
    )
    
    dist_hat = MvNormal(mu_hat, Hermitian(s2_y_hat * Sig_y_hat))
    D_hat = -2 * logpdf(dist_hat, y)
    
    # 3. Compute Effective Number of Parameters (pD) and DIC
    p_D = D_bar - D_hat
    DIC = D_bar + p_D  # Equivalent to 2 * D_bar - D_hat
    
    println("Posterior Mean Deviance (D_bar): $D_bar")
    println("Deviance at Posterior Mean (D_hat): $D_hat")
    println("Effective Number of Parameters (p_D): $p_D")
    println("----------------------------------------")
    println("DIC: $DIC")
    
    return DIC, p_D
end

dic_val, p_d = calculate_DIC(outDict, y, X, K, dsij)

# === For beta_0 and no thetas === #

# Deviance at Posterior Mean (D_hat): -165933.47515300883
# Effective Number of Parameters (p_D): 420.38150398473954
# ----------------------------------------
# DIC: -165092.71214503935

# === For beta_0 and thetas === #

# Deviance at Posterior Mean (D_hat): -207906.7722116881
# Effective Number of Parameters (p_D): 826.8237313923601
# ----------------------------------------
# DIC: -206253.12474890338

# === For no beta_0 and yes thetas === #
# Deviance at Posterior Mean (D_hat): -208174.79141174458
# Effective Number of Parameters (p_D): 848.8671199558012
# ----------------------------------------
# DIC: -206477.05717183297
# (-206477.05717183297, 848.8671199558012)

# === For no beta_0, :dist2fresh_diff_sq, :lat_diff_sq, and yes thetas === #

# Deviance at Posterior Mean (D_hat): -208173.4750532616
# Effective Number of Parameters (p_D): 851.3997187232017
# ----------------------------------------
# DIC: -206470.67561581518
# (-206470.67561581518, 851.3997187232017)

# === beta_0, alpha ds_ij, everything but dist2fresh and no squared terms, no thetas === #

# Deviance at Posterior Mean (D_hat): -167058.8640155453
# Effective Number of Parameters (p_D): 439.96121646335814
# ----------------------------------------
# DIC: -166178.94158261857
# (-166178.94158261857, 439.96121646335814)