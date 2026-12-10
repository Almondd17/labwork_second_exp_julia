using CSV
using DataFrames
using Statistics
using Printf
using Plots

#consts instrument uncertainties
const g = 9.81
const M = 0.01662              # kg
const delta_M = 0.00001        # kg (0.01 g)
const h_s = 0.225              # m
const delta_h_s = 0.0005       # m (0.5 mm)
const delta_h_b = 0.0005       # m (0.5 mm)
const delta_D = 0.0005         # m (0.5 mm)

const r_ball = 0.0070          # m
const delta_r_ball = 0.0005    # m (0.5 mm)
const w = 0.0080               # m (track width)
const delta_w = 0.0005         # m (0.5 mm)

df = CSV.read(joinpath(@__DIR__, "data.csv"), DataFrame)

h_b = df.h_b_cm ./ 100.0 #get the h_b column in meters

d_cols = names(df, r"^D\d+") #array of all distances
D_matrix = Matrix(df[:,d_cols])./100.0 #convert distances to meters
D_sq_matrix = D_matrix .^ 2 ##square each value

##sort in ascending order
idx = sortperm(h_b)
h_b = h_b[idx]
D_matrix = D_matrix[idx, :]
D_sq_matrix = D_sq_matrix[idx, :]

# 5. Compute row-wise mean and total uncertainty of <D^2> (handling missing cells safely)
n_rows = length(h_b)
D_avg = zeros(n_rows)
D_sq_avg = zeros(n_rows)
delta_D_sq = zeros(n_rows)

for i in 1:n_rows
    valid_D = collect(skipmissing(D_matrix[i, :]))
    valid_D2 = collect(skipmissing(D_sq_matrix[i, :]))
    N = length(valid_D2)
    
    ##create average for each h_b
    D_avg[i] = mean(valid_D)
    D_sq_avg[i] = mean(valid_D2)
    
    ##deviation over sqrt(N) for the statistical error of the D^2 
    stat_error = std(valid_D2) / sqrt(N)
    ruler_error = 2.0 * D_avg[i] * delta_D ##ruler D^2 ERROR
    delta_D_sq[i] = sqrt(stat_error^2 + ruler_error^2) ##total error
end

#constant factor k = Mg/(4h_s) and its uncertainty
k = (M * g) / (4 * h_s)
delta_k = k * sqrt((delta_M / M)^2 + (delta_h_s / h_s)^2)

#Ek and its uncertainty for each h_b
Ek = k .* D_sq_avg
delta_Ek = sqrt.((D_sq_avg .* delta_k).^2 .+ (k .* delta_D_sq).^2)

println(@sprintf("Constant factor k = %.6f ± %.6f N/m\n", k, delta_k))
println("h_b [m]  |  <D^2> [m^2]       |  Ek^(cm) [J]")
println("-"^52)
for i in 1:n_rows ##print needed data
    println(@sprintf("%.4f   |  %.6f ± %.6f  |  %.6f ± %.6f",
        h_b[i], D_sq_avg[i], delta_D_sq[i], Ek[i], delta_Ek[i]))
end

#E_spin calculations: calculate r spin and its uncertainty
r_spin = sqrt(r_ball^2 - (w / 2)^2)
delta_r_spin = sqrt(((r_ball / r_spin) * delta_r_ball)^2 + ((-w / (4 * r_spin)) * delta_w)^2)
spin_factor = (2.0 / 5.0) * (r_ball / r_spin)^2 #constant factor for E_spin calculation

E_spin = spin_factor .* Ek##get each E_spin
delta_E_spin = E_spin .* sqrt.(##E spin error as calculated in docs
    (delta_r_ball / r_ball)^2 +
    (2.0 * delta_r_spin / r_spin)^2 .+
    (delta_Ek ./ Ek).^2
)

#data for the second graph: Ek/U vs U
U = M .* g .* h_b ##total energy U
##Ek/U results + error
delta_U = U .* sqrt.((delta_M / M)^2 .+ (delta_h_b ./ h_b).^2)
Ek_over_U = Ek ./ U
delta_Ek_over_U = Ek_over_U .* sqrt.((delta_Ek ./ Ek).^2 .+ (delta_U ./ U).^2)

spin_over_U = (E_spin ./ U) .* 100.0 ##get the spin/U percentage for the lab report
delta_spin_over_U = spin_over_U .* sqrt.(
    (delta_r_ball / r_ball)^2 +
    (2.0 * delta_r_spin / r_spin)^2 .+
    (delta_D_sq ./ D_sq_avg).^2 .+
    (delta_h_s / h_s)^2 .+
    (delta_h_b ./ h_b).^2
)

avg_spin_over_U = mean(spin_over_U)##e spin percentage average and error
delta_avg_spin_over_U = sqrt(sum(delta_spin_over_U .^ 2)) / length(spin_over_U)

println("\nh_b [m]  |  E_spin/U [%] ± uncertainty [%]")
println("-"^65)
for i in 1:n_rows
    println(h_b[i], "   |  ", spin_over_U[i], " ± ", delta_spin_over_U[i])
end

println("\nAverage E_spin/U [%]: ", avg_spin_over_U, " ± ", delta_avg_spin_over_U)

#Ek vs h_b
p1 = scatter(
    h_b,
    Ek,
    xerror = fill(delta_h_b, n_rows),
    yerror = delta_Ek,
    label  = "Experimental Eₖ⁽ᶜᵐ⁾",
    xlabel = "h_b [m]",
    ylabel = "Eₖ⁽ᶜᵐ⁾ [J]",
    title  = "Kinetic Energy Eₖ⁽ᶜᵐ⁾ vs Release height",
    legend = :topleft,
    markersize = 2,
    markerstrokewidth = 0.5,
    msc = :black,
    color = :dodgerblue,
    grid = true,
    dpi = 300,
)

display(p1)
savefig(p1, "Ek_vs_hb.png")

#Ek/U vs U
p2 = scatter(
    U,
    Ek_over_U,
    xerror = delta_U,
    yerror = delta_Ek_over_U,
    label  = "Experimental Eₖ/U",
    xlabel = "U [J]",
    ylabel = "Eₖ/U",
    title  = "Eₖ/U vs Potential Energy U",
    legend = :topleft,
    markersize = 2,
    markerstrokewidth = 0.5,
    msc = :black,
    color = :dodgerblue,
    grid = true,
    dpi = 300,
)

display(p2)
savefig(p2, joinpath(@__DIR__, "Ek_over_U_vs_U.png"))

#save results to csv
results_df = DataFrame(
    h_b_m = h_b,
    U_J = U,
    D_sq_avg_m2 = D_sq_avg,
    delta_D_sq_m2 = delta_D_sq,
    Ek_J = Ek,
    delta_Ek_J = delta_Ek,
    E_spin_J = E_spin,
    delta_E_spin_J = delta_E_spin,
    E_spin_over_U_pct = spin_over_U,
    delta_E_spin_over_U_pct = delta_spin_over_U
)

CSV.write("ek_results.csv", results_df)

#E loss calculations with our results
E_loss = U .- Ek .- E_spin

#
#E_k^(cm) + E_k^(s) = (1 + spin_factor) * Ek
total_kin_factor = 1.0 + spin_factor

#spin factor partial derivatives
denom_spin = r_ball^2 - (w / 2)^2
dspin_drball = (2.0 / 5.0) * (-2.0 * r_ball * (w / 2)^2) / (denom_spin^2)
dspin_dw     = (2.0 / 5.0) * (r_ball^2 * (w / 2.0)) / (denom_spin^2)

#E_loss partial derivatives
dEloss_dM      = g .* h_b .- (g / (4 * h_s)) .* total_kin_factor .* D_sq_avg
dEloss_dhb     = M .* g
dEloss_dhs     = (M * g / (4 * h_s^2)) .* total_kin_factor .* D_sq_avg
dEloss_dDsq    = -k * total_kin_factor
dEloss_drball  = -Ek .* dspin_drball
dEloss_dw      = -Ek .* dspin_dw

#E_loss uncertainties
delta_E_loss = sqrt.(
    (dEloss_dM .* delta_M).^2 .+
    (dEloss_dhb .* delta_h_b).^2 .+
    (dEloss_dhs * delta_h_s).^2 .+
    (dEloss_dDsq .* delta_D_sq).^2 .+
    (dEloss_drball .* delta_r_ball).^2 .+
    (dEloss_dw .* delta_w).^2
)


E_loss_over_U = E_loss ./ U
E_loss_over_U_pct = E_loss_over_U .* 100.0

kin_ratio_term = D_sq_avg .* total_kin_factor ./ (4.0 * h_s .* h_b)

#partial derivatives
df_dDsq   = -total_kin_factor ./ (4.0 * h_s .* h_b)
df_dhs    = kin_ratio_term ./ h_s
df_dhb    = kin_ratio_term ./ h_b
df_drball = -(D_sq_avg .* dspin_drball) ./ (4.0 * h_s .* h_b)
df_dw     = -(D_sq_avg .* dspin_dw) ./ (4.0 * h_s .* h_b)

#total E_loss/U uncertainty
delta_E_loss_over_U = sqrt.(
    (df_dDsq .* delta_D_sq).^2 .+
    (df_dhs .* delta_h_s).^2 .+
    (df_dhb .* delta_h_b).^2 .+
    (df_drball .* delta_r_ball).^2 .+
    (df_dw .* delta_w).^2
)
delta_E_loss_over_U_pct = delta_E_loss_over_U .* 100.0

#printing results for analysis
println("\nh_b [m]  |  E_loss [J] ± err [J]    |  E_loss/U [%] ± err [%]")
println("-"^72)
for i in 1:n_rows
    println(@sprintf("%.4f   |  %.6f ± %.6f   |  %.2f ± %.2f",
        h_b[i], E_loss[i], delta_E_loss[i], E_loss_over_U_pct[i], delta_E_loss_over_U_pct[i]))
end

#E_loss vs U
p3 = scatter(
    U,
    E_loss,
    xerror = delta_U,
    yerror = delta_E_loss,
    label  = "Experimental E_loss",
    xlabel = "U [J]",
    ylabel = "E_loss [J]",
    title  = "Energy Loss E_loss vs Potential Energy U",
    legend = :topleft,
    markersize = 3,
    markerstrokewidth = 0.5,
    msc = :black,
    color = :dodgerblue,
    grid = true,
    dpi = 300,
)

display(p3)
savefig(p3, joinpath(@__DIR__, "E_loss_vs_U.png"))

#table referenced potential energy for Week 2 (h_s + h_b)
U_total_w2 = M .* g .* (h_s .+ h_b)
delta_U_total_w2 = sqrt.(
    (g .* (h_s .+ h_b) .* delta_M).^2 .+
    (M * g * delta_h_b)^2 .+
    (M * g * delta_h_s)^2
)

#week 3 heights in mm converted to meters
heights_mm_w3 = [380.0, 400.0, 410.0, 420.0, 440.0]
hs_w3_m = heights_mm_w3 ./ 1000.0
U_w3 = M .* g .* hs_w3_m

#Tracker delta_h values (calibrated with 1 unit = 100 mm = 0.1 m)
delta_h_samples_m = [
    [0.048, 0.053] ./ 10.0,                      #380mm
    [0.100, 0.651, 0.240, 0.236] ./ 10.0,        #400mm
    [0.110, 0.090, 0.050, 0.130] ./ 10.0,        #410mm
    [0.116, 0.118, 0.176, 0.103] ./ 10.0,        #420mm
    [2.218, 0.230, 0.250, 0.270, 0.112] ./ 10.0, #440mm
]

#mean delta_h in meters and E_loss/U
mean_dh_w3 = [mean(s) for s in delta_h_samples_m]
Eloss_over_U_w3 = mean_dh_w3 ./ hs_w3_m
Eloss_over_U_w3_pct = Eloss_over_U_w3 .* 100.0

#uncertainties SEM
delta_dh_w3 = [std(s) / sqrt(length(s)) for s in delta_h_samples_m]

delta_Eloss_over_U_w3 = Eloss_over_U_w3 .* sqrt.(
    (delta_dh_w3 ./ mean_dh_w3).^2 .+ (delta_h_s ./ hs_w3_m).^2
)
delta_Eloss_over_U_w3_pct = delta_Eloss_over_U_w3 .* 100.0

delta_U_w3 = sqrt.(
    (g .* hs_w3_m .* delta_M).^2 .+
    (M * g * delta_h_s)^2
)

delta_Eloss_w3 = M .* g .* delta_dh_w3

println("\nWeek 3 Results & Uncertainties:")
println("Height [mm] | dE_loss [J] | E_loss/U [%] ± d(E_loss/U) [%]")
println("-"^62)
for i in eachindex(heights_mm_w3)
    println(@sprintf("%11.0f | %.6f    | %6.2f%% ± %5.2f%%",
        heights_mm_w3[i], delta_Eloss_w3[i], Eloss_over_U_w3_pct[i], delta_Eloss_over_U_w3_pct[i]))
end

#table referenced E_loss/U and uncertainty for Week 2: U_total = M * g * (h_s + h_b)
E_loss_over_U_total_w2 = E_loss ./ U_total_w2
E_loss_over_U_total_w2_pct = E_loss_over_U_total_w2 .* 100.0

H_w2 = h_s .+ h_b
A_w2 = total_kin_factor .* D_sq_avg ./ (4.0 * h_s)

df_new_dDsq   = -(total_kin_factor ./ (4.0 * h_s)) ./ H_w2
df_new_dhb    = (H_w2 .- (h_b .- A_w2)) ./ (H_w2 .^ 2)
df_new_dhs    = ((A_w2 ./ h_s) .* H_w2 .- (h_b .- A_w2)) ./ (H_w2 .^ 2)
df_new_drball = -(D_sq_avg .* dspin_drball ./ (4.0 * h_s)) ./ H_w2
df_new_dw     = -(D_sq_avg .* dspin_dw ./ (4.0 * h_s)) ./ H_w2

delta_E_loss_over_U_total_w2 = sqrt.(
    (df_new_dDsq .* delta_D_sq).^2 .+
    (df_new_dhs .* delta_h_s).^2 .+
    (df_new_dhb .* delta_h_b).^2 .+
    (df_new_drball .* delta_r_ball).^2 .+
    (df_new_dw .* delta_w).^2
)
delta_E_loss_over_U_total_w2_pct = delta_E_loss_over_U_total_w2 .* 100.0

println("\nWeek 2 Ground-Referenced Results (U_total = Mg(h_s + h_b)):")
println("h_b [m]  | U_total [J] ± err [J] | E_loss/U_total [%] ± err [%]")
println("-"^66)
for i in 1:n_rows
    println(@sprintf("%.4f   | %.6f ± %.6f   | %6.2f%% ± %5.2f%%",
        h_b[i], U_total_w2[i], delta_U_total_w2[i],
        E_loss_over_U_total_w2_pct[i], delta_E_loss_over_U_total_w2_pct[i]))
end
println(@sprintf("\nMean Week 2 (ground-referenced): %.2f%% ± %.2f%%",
    mean(E_loss_over_U_total_w2_pct), mean(delta_E_loss_over_U_total_w2_pct)))

#E_loss/U vs U (weeks 2 & 3)
p_ratio_combined = scatter(
    U_total_w2,
    E_loss_over_U_total_w2_pct,
    xerror = delta_U_total_w2,
    yerror = delta_E_loss_over_U_total_w2_pct,
    label  = "Week 2 (U = Mg(h_s + h_b))",
    xlabel = "Initial Potential Energy U [J]",
    ylabel = "E_loss / U [%]",
    title  = "E_loss / U vs Potential Energy U (Weeks 2 & 3)",
    legend = :topright,
    markersize = 3,
    markerstrokewidth = 0.5,
    msc = :black,
    color = :dodgerblue,
    grid = true,
    dpi = 300,
)

scatter!(
    p_ratio_combined,
    U_w3,
    Eloss_over_U_w3_pct,
    xerror = delta_U_w3,
    yerror = delta_Eloss_over_U_w3_pct,
    label  = "Week 3 (U = Mgh)",
    markersize = 3,
    markerstrokewidth = 0.6,
    msc = :black,
    color = :crimson,
)

display(p_ratio_combined)
savefig(p_ratio_combined, joinpath(@__DIR__, "E_loss_over_U_vs_U_combined.png"))

p_w2_ratio = scatter(
    U,
    E_loss_over_U_pct,
    xerror = delta_U,
    yerror = delta_E_loss_over_U_pct,
    label  = "Week 2 Experimental E_loss / U [%]",
    xlabel = "Potential Energy U = M g h_b [J]",
    ylabel = "E_loss / U [%]",
    title  = "Week 2: E_loss / U [%] vs Potential Energy U",
    legend = :topright,
    markersize = 4,
    markerstrokewidth = 0.6,
    msc = :black,
    color = :dodgerblue,
    grid = true,
    dpi = 300,
)

display(p_w2_ratio)
savefig(p_w2_ratio, joinpath(@__DIR__, "week2_Eloss_over_U_vs_U.png"))