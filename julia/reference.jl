# Analytic references (Julia, stdlib only): normal-shock jump, Billig values, theta-beta-M.
# usage: julia reference.jl 6 ../runs/hlle_vl_96/sol.dat
using Printf, DelimitedFiles
const γ = 1.4
normal_shock(M) = (ρ = (γ+1)M^2/((γ-1)M^2+2), p = 1 + 2γ/(γ+1)*(M^2-1))
billig(M) = (Δ = 0.386exp(4.67/M^2), Rc = 1.386exp(1.8/(M-1)^0.75))
function wave_angle(M, θ)           # weak solution of θ-β-M (3.15) by bisection
    f(β) = 2cot(β)*(M^2*sin(β)^2-1)/(M^2*(γ+cos(2β))+2) - tan(θ)
    lo, hi = asin(1/M)+1e-9, deg2rad(60)
    for _ in 1:200; mid=(lo+hi)/2; f(lo)*f(mid) <= 0 ? (hi=mid) : (lo=mid); end
    (lo+hi)/2
end
M = parse(Float64, ARGS[1]); ns = normal_shock(M); b = billig(M)
@printf "M=%g  normal shock rho2/rho1=%.4f p2/p1=%.4f\n" M ns.ρ ns.p
@printf "Billig  Delta/R=%.4f  Rc/R=%.4f  kappa0*R=%.4f\n" b.Δ b.Rc 1/b.Rc
@printf "ramp 15deg: beta=%.3f deg\n" rad2deg(wave_angle(M, deg2rad(15)))
if length(ARGS) ≥ 2                  # stagnation-line check against the solver
    d = readdlm(ARGS[2], comments=true, comment_char='#')
    hdr = split(readline(ARGS[2])); Nr = parse(Int, hdr[end-2])
    ρ, p = d[1:Nr, 3], d[1:Nr, 6]   # first ray = stagnation line
    k = argmax(ρ)
    @printf "solver stagnation-line max rho=%.4f (normal-shock %.4f), wall p=%.3f\n" ρ[k] ns.ρ p[1]
    # Rayleigh pitot pressure behind normal shock
    pit = ns.p * ((1+(γ-1)/2*((M^2+2/(γ-1))/(2γ/(γ-1)*M^2-1)))^(γ/(γ-1)))
    @printf "wall p=%.3f vs Rayleigh pitot (isentropic stag. of post-shock state)\n" p[1]
end
