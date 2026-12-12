using LinearAlgebra
using Plots

T = 20
shock = -1
E_c_future = 0.0
taus = 0:T


# === Countercyclical Case in THANK ===

σ   = 1.0
ϕ   = 0.5
κ   = 0.02
φ   = 2.0

s1  = 0.9460
h1  = 0.8905
τD1 = 0.2725
Γ   = 1.0
Y   = 1.0
sY  = 0.2

λ1 = (1 - s1) / (2 - s1 - h1)
χ1 = 1 + φ * (1 - τD1 / λ1)
s̃1 = 1 - ((1 - s1) * Γ^(1/σ)) / (s1 + (1 - s1) * Γ^(1/σ))
δ̃1 = 1 + (χ1 - 1) * (1 - s̃1) / (1 - λ1 * χ1)
η1 = (sY * Y / (1 - s1)) * (1 - Γ^(-1/σ)) * (1 - s̃1) * (σ * (1 - λ1) / (1 - λ1 * χ1))
Λ1 = σ * (1 - λ1) / (1 - λ1 * χ1)
ν1 = (δ̃1 + Λ1 * κ) / ((1 - η1) + Λ1 * ϕ * κ)
B1 = Λ1 / ((1 - η1) + Λ1 * ϕ * κ)
ϕ_star_1 = 1 + (δ̃1 + η1 -1)/(κ*Λ1)

# === Procyclical Case in THANK ===
s2   = 0.74
h2   = 0.473
τD2  = 0.363

λ2 = (1 - s2) / (2 - s2 - h2)
χ2 = 1 + φ * (1 - τD2 / λ2)
s̃2 = 1 - ((1 - s2) * Γ^(1/σ)) / (s2 + (1 - s2) * Γ^(1/σ))
δ̃2 = 1 + (χ2 - 1) * (1 - s̃2) / (1 - λ2 * χ2)
η2 = (sY * Y / (1 - s2)) * (1 - Γ^(-1/σ)) * (1 - s̃2) * (σ * (1 - λ2) / (1 - λ2 * χ2))
Λ2 = σ * (1 - λ2) / (1 - λ2 * χ2)
ν2 = (δ̃2 + Λ2 * κ) / ((1 - η2) + Λ2 * ϕ * κ)
B2 = Λ2 / ((1 - η2) + Λ2 * ϕ * κ)
ϕ_star_2 = 1 + (δ̃2 + η2 -1)/(κ*Λ2)

# === RANK ===

ν3 = (1+σ*κ) / (1 + σ * ϕ * κ)
B3 = σ / (1 + σ * ϕ * κ)
ϕ_star_3 = 1 

# === Compute c(τ) for each case ===
c1 = [ν1^(T+1) * E_c_future - B1 * (ν1^τ * shock) for τ in taus]
c2 = [ν2^(T+1) * E_c_future - B2 * (ν2^τ * shock) for τ in taus]
c3 = [ν3^(T+1) * E_c_future - B3 * (ν3^τ * shock) for τ in taus]

# === Plot both ===
default(fontfamily = "Times New Roman",
      marker = :none,framestyle = :box, 
      foreground_color_subplot = :black,
      background_color = :white, 
      legend_background_color = :white, 
      background_color_inside = RGB(248/255, 248/255,248/255),
      grid = true, gridalpha = 0.015)

xmax = maximum(taus)
 
p7 = plot(taus, c1,
     label = "Countercyclical THANK (χ = $(round(χ1, digits=2)))",
     xlabel = "Shock Horizon τ",
     ylabel = "Time-Zero Consumption (Output) Response",
     title = "Figure 5. Monetary Policy and Forward Guidance in THANK and RANK",
     legendfontsize = 8,
     guidefontsize = 11,
     titlefontsize = 11,
     tickfontsize = 10,
     linewidth = 1.15,
     linestyle = :dot,
     linecolor = :orangered,
     xlims = (0, xmax),
     ylims = (0, 2.5),
     xticks = 0:5:xmax,
     yticks = 0.5:0.5:2.5)

plot!(taus, c2,
      label = "Procyclical THANK (χ = $(round(χ2, digits=2)))",
      linewidth = 1.15,
      linestyle = :dashdot,
      linecolor = :black)

plot!(taus, c3,
      label = "RANK (ϕ = 0.5 < 1)",
      linewidth = 1.15,
      linestyle = :dashdot,
      linecolor = :purple)

savefig(p7,"CMPFG")
