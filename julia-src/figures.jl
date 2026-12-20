# Black-and-white Julia figures (CairoMakie) + an independent Julia re-measurement of the shock.
# usage (from hypersonic-shock-geometry/):  julia --project=julia-src julia-src/figures.jl
using CairoMakie, DelimitedFiles, Printf, Statistics, LinearAlgebra
CairoMakie.activate!(type = "pdf")
const γ = 1.4
const COLOR = get(ENV, "COLOR", "0") == "1"   # COLOR=1 -> colour set in figs_color/, default black-and-white set in figs_bw/
const CMAP = COLOR ? :viridis : Reverse(:grays)
set_theme!(Theme(fontsize = 9, backgroundcolor = :white, palette = (color = COLOR ? Makie.wong_colors() : [:black], linestyle = [:solid, :dash, :dot, :dashdot]),
    Axis = (xgridvisible = false, ygridvisible = false, topspinevisible = true, rightspinevisible = true), Lines = (linewidth = 1.0,),
    Legend = (framevisible = false,)))
outdir = COLOR ? "figures/color" : "figures/bw"; mkpath(outdir)
# ---- analytic relations
normal_shock(M) = ((γ+1)M^2/((γ-1)M^2+2), 1 + 2γ/(γ+1)*(M^2-1))
billig(M) = (0.386exp(4.67/M^2), 1.386exp(1.8/(M-1)^0.75))
function wave_angle(M, θ)
    f(β) = 2cot(β)*(M^2*sin(β)^2-1)/(M^2*(γ+cos(2β))+2) - tan(θ)
    lo, hi = asin(1/M)+1e-9, deg2rad(70)
    f(lo)*f(hi) > 0 && error("detached")
    for _ in 1:200; mid=(lo+hi)/2; f(lo)*f(mid) <= 0 ? (hi=mid) : (lo=mid); end; (lo+hi)/2
end
function load(path)
    h = split(readline(path)); Nt, Nr = parse(Int, h[end-3]), parse(Int, h[end-2]); d = readdlm(path, comments = true, comment_char = '#')
    g(k) = reshape(d[:, k], Nr, Nt)            # [j, i]
    (Nt = Nt, Nr = Nr, x = g(1), y = g(2), ρ = g(3), u = g(4), v = g(5), p = g(6))
end
# ---- Fig J1: analytic references
Ms = range(2, 20, length = 200)
fig = Figure(size = (480, 300))
a1 = Axis(fig[1, 1], xlabel = "Mach number", ylabel = "stand-off Δ/R", title = "(a) Billig stand-off")
lines!(a1, Ms, [billig(M)[1] for M in Ms]); scatter!(a1, [6], [billig(6)[1]], color = :black, marker = :circle, markersize = 6)
text!(a1, 6.4, billig(6)[1]+0.03, text = "M=6: 0.4395")
a2 = Axis(fig[1, 2], xlabel = "Mach number", ylabel = "shock curvature κ₀R", title = "(b) Billig curvature at the axis")
lines!(a2, Ms, [1/billig(M)[2] for M in Ms]); scatter!(a2, [6], [1/billig(6)[2]], color = :black, marker = :circle, markersize = 6)
text!(a2, 6.4, 1/billig(6)[2]+0.02, text = "M=6: 0.4212")
save(joinpath(outdir, "j1_billig.pdf"), fig)
fig = Figure(size = (480, 300))
a1 = Axis(fig[1, 1], xlabel = "Mach number", ylabel = "ρ₂/ρ₁", title = "(a) normal shock density ratio"); lines!(a1, Ms, [normal_shock(M)[1] for M in Ms]); hlines!(a1, [(γ+1)/(γ-1)], linestyle = :dash)
text!(a1, 10, (γ+1)/(γ-1)-0.5, text = "limit 6")
a2 = Axis(fig[1, 2], xlabel = "Mach number", ylabel = "p₂/p₁", title = "(b) normal shock pressure ratio"); lines!(a2, Ms, [normal_shock(M)[2] for M in Ms])
save(joinpath(outdir, "j2_normal_shock.pdf"), fig)
# θ-β-M
fig = Figure(size = (480, 300)); ax = Axis(fig[1, 1], xlabel = "flow deflection θ (deg)", ylabel = "wave angle β (deg)", title = "θ–β–M weak branch")
for (k, M) in enumerate((2.0, 4.0, 6.0, 10.0, 20.0))
    θs = deg2rad.(range(0.5, 40, length = 120)); bs = Float64[]; ths = Float64[]
    for θ in θs; try; push!(bs, rad2deg(wave_angle(M, θ))); push!(ths, rad2deg(θ)); catch; end; end
    # keep only θ below detachment: weak solution must stay below the maximum-deflection angle
    keep = collect(eachindex(bs))
    lines!(ax, ths[keep], bs[keep], linestyle = [:solid, :dash, :dot, :dashdot, (:dot, :dense)][k], label = "M=$(Int(M))")
end
axislegend(ax, position = :rb); save(joinpath(outdir, "j3_theta_beta_M.pdf"), fig)
# ---- fields (grayscale)
f96 = load("runs/long_hlle_va/sol.dat")
mach(f) = hypot.(f.u, f.v) ./ sqrt.(γ .* f.p ./ f.ρ)
function mirrored(f, q)        # half plane -> full plane arrays [j, i]
    X = hcat(f.x, f.x); Y = hcat(f.y, -f.y); Q = hcat(q, q); X, Y, Q
end
fig = Figure(size = (520, 300))
for (c, (q, t)) in enumerate(((f96.ρ, "(a) density"), (mach(f96), "(b) Mach number")))
    ax = Axis(fig[1, c], title = t, aspect = DataAspect(), limits = (-2, 3, -2.5, 2.5), xlabel = "x/R", ylabel = c == 1 ? "y/R" : "")
    X, Y, Q = mirrored(f96, q)
    # tessellate: each cell centre as one patch via surface on the structured grid
    sf = surface!(ax, X, Y, zeros(size(Q)); color = Q, colormap = CMAP, shading = NoShading)
    θ = range(0, 2π, length = 200); poly!(ax, Point2f.(cos.(θ), sin.(θ)), color = :white, strokewidth = 0.8, strokecolor = :black)
    Colorbar(fig[2, c], sf, vertical = false, flipaxis = false, height = 6)
end
save(joinpath(outdir, "j4_fields_96.png"), fig, px_per_unit = 5)  # raster: a vector mesh of every cell is ~77 MB
# ---- independent Julia measurement of the shock: midpoint crossing per ray, quadratic fit for κ₀
function shock_points(f; ymax = 3.4)
    P = Tuple{Float64,Float64}[]
    for i in 1:f.Nt
        f.y[1, i] < 0 && continue
        r = hypot.(f.x[:, i], f.y[:, i]); ρ = f.ρ[:, i]
        ρ1 = median(ρ[end-5:end]); j2 = findlast(>(1.5*ρ1), ρ); (j2 === nothing || j2 >= length(ρ)-8) && continue
        ρ2 = maximum(ρ[max(1, j2-8):j2]); mid = 0.5*(ρ1+ρ2); j = j2
        while j < length(ρ)-1 && ρ[j+1] > mid; j += 1; end
        t = (ρ[j]-mid)/(ρ[j]-ρ[j+1]); rs = r[j] + t*(r[j+1]-r[j]); ang = atan(f.y[j, i], f.x[j, i])
        xs, ys = rs*cos(ang), rs*sin(ang); xs < -0.3 && ys < ymax && push!(P, (xs, ys))
    end; P
end
function kappa0(P; ymax = 0.5)           # fit x = x0 - a y²/2 ... curvature at axis of x(y) = c0 + c2 y² -> κ = -2c2 (up to sign)
    Q = [p for p in P if p[2] < ymax]; A = hcat(ones(length(Q)), [q[2]^2 for q in Q], [q[2]^4 for q in Q]); c = A \ [q[1] for q in Q]; (-c[1], 2c[2]) # standoff = -c0 - 1? returns (-x0, κ0)
end
Δ0, Rc = billig(6); xb(y) = begin b = asin(1/6); -(1+Δ0 - Rc/tan(b)^2*(sqrt(1+(y*tan(b)/Rc)^2)-1)) end
res = open(joinpath(outdir, "julia_results.txt"), "w")
println(res, "Julia re-measurement (midpoint crossing + quartic-in-y fit over |y|<0.5), Billig M=6: standoff $(round(1+Δ0-1, digits=4)) kappa0 $(round(1/Rc, digits=4))")
cases = [("48x120", "runs/grid_48/sol.dat"), ("96x240", "runs/long_hlle_va/sol.dat"), ("192x480", "runs/grid_192/sol.dat"),
         ("OF 48x120", "openfoam/sol/of48_t20.dat"), ("OF 96x240", "openfoam/sol/of96_t20.dat"), ("OF 192x480", "openfoam/sol/of192_t20.dat")]
fig = Figure(size = (520, 320)); ax1 = Axis(fig[1, 1], xlabel = "y/R", ylabel = "x/R", title = "(a) shock position", limits = (0, 3.4, -1.6, 0.0))
ax2 = Axis(fig[1, 2], xlabel = "y/R", ylabel = "x_shock − x_Billig  (R)", title = "(b) deviation from Billig", limits = (0, 2.4, -0.04, 0.04))
ls = [:solid, :dash, :dot, :dashdot, (:dash, :dense), (:dot, :dense)]
yy = range(0, 3.4, length = 200); lines!(ax1, yy, xb.(yy), color = :black, linewidth = 2.2, label = "Billig")
for (k, (lab, path)) in enumerate(cases)
    f = load(path); P = shock_points(f); ys = [p[2] for p in P]; xs = [p[1] for p in P]; o = sortperm(ys); ys, xs = ys[o], xs[o]
    lines!(ax1, ys, xs, linestyle = ls[k], label = lab); lines!(ax2, ys, xs .- xb.(ys), linestyle = ls[k])
    so, k0 = kappa0(P); ymax = 1.5; sel = ys .< ymax
    @printf(res, "%-11s npts=%3d  stand-off(x0) %.4f  kappa0(quartic fit |y|<0.5) %.3f  rms dev from Billig (y<1.5) %.4f R\n", lab, length(P), -xs[argmin(ys)]-1, abs(k0), sqrt(mean((xs[sel] .- xb.(ys[sel])).^2)))
end
axislegend(ax1, position = :rt, labelsize = 7, nbanks = 2); save(joinpath(outdir, "j5_shock_vs_billig.pdf"), fig)
# ---- stagnation-line profiles
fig = Figure(size = (480, 300)); ax = Axis(fig[1, 1], xlabel = "distance from wall r−1", ylabel = "ρ", title = "stagnation-line density", limits = (0, 1.2, 0.5, 6))
for (k, (lab, path)) in enumerate(cases)
    f = load(path); i = argmin(abs.(f.y[1, :]) .+ (f.x[1, :] .> 0) .* 10); r = hypot.(f.x[:, i], f.y[:, i]); lines!(ax, r .- 1, f.ρ[:, i], linestyle = ls[k], label = lab)
    @printf(res, "%-11s stagnation-line wall density %.3f  wall pressure %.3f\n", lab, f.ρ[1, i], f.p[1, i])
end
ρ2, p2 = normal_shock(6); hlines!(ax, [ρ2], color = :black, linestyle = :dot, linewidth = 0.6); text!(ax, 0.05, ρ2-0.45, text = "normal-shock ρ₂/ρ₁ = 5.27")
axislegend(ax, position = :rc, labelsize = 7); save(joinpath(outdir, "j6_stagnation_line.pdf"), fig)
# pitot (rayleigh) stagnation pressure behind normal shock as a check of wall pressure
pitot(M) = ((γ+1)^2*M^2/(4γ*M^2-2(γ-1)))^(γ/(γ-1)) * (1-γ+2γ*M^2)/(γ+1)
@printf(res, "Rayleigh pitot p0'/p1 at M=6: %.3f (inviscid stagnation-point wall pressure, nondim. p1=1)\n", pitot(6)); close(res)
println(read(joinpath(outdir, "julia_results.txt"), String))
