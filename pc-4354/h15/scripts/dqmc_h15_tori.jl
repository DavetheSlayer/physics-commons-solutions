# Standardized PC-4354 Block H15 DQMC finite-T torus benchmark
# Measures E/N, <n>, <sgn>, P_L, P_L_conn, Q_L, distance-binned C_d(r) and C_d^{conn}(r),
# and spin structure factor S(pi,pi) on LxL periodic tori at U=8, t'=-0.2, n=7/8.
using SmoQyDQMC
import SmoQyDQMC.LatticeUtilities as LU
import SmoQyDQMC.JDQMCFramework as dqmcf
import SmoQyDQMC.MuTuner as mt
using LinearAlgebra, Random, Printf, Statistics

function to_json(x)
    if x isa Nothing
        return "null"
    elseif x isa Bool
        return x ? "true" : "false"
    elseif x isa Integer
        return string(x)
    elseif x isa AbstractFloat
        return (isnan(x) || isinf(x)) ? "null" : repr(Float64(x))
    elseif x isa AbstractString
        return "\"" * replace(x, "\\" => "\\\\", "\"" => "\\\"") * "\""
    elseif x isa AbstractVector
        return "[" * join([to_json(v) for v in x], ", ") * "]"
    elseif x isa AbstractDict
        ks = sort(collect(keys(x)), by=string)
        return "{" * join([to_json(string(k)) * ": " * to_json(x[k]) for k in ks], ", ") * "}"
    else
        return to_json(string(x))
    end
end

function build_dwave_A(L::Int)
    N = L * L
    A = zeros(Float64, N, N)
    # SmoQyDQMC LatticeUtilities site index: (x, y) with 0-based x,y -> idx = y*L + x + 1 (check!)
    # Let's use LU.site_to_loc / loc_to_site directly from lattice instead of assuming ordering!
    return A
end

function build_dwave_A_from_lattice(unit_cell, lattice)
    L = lattice.L[1]
    N = L * L
    A = zeros(Float64, N, N)
    coords = Vector{Tuple{Int,Int}}(undef, N)
    for i in 1:N
        # unit cell index is i (1 orbital per unit cell)
        l = zeros(Int, 2)
        LU.site_to_loc!(l, i, unit_cell, lattice)
        coords[i] = (l[1], l[2])
    end
    loc_to_idx = Dict{Tuple{Int,Int}, Int}()
    for i in 1:N
        loc_to_idx[coords[i]] = i
    end
    for i in 1:N
        x, y = coords[i]
        for (dx, dy, eta) in ((1,0,1.0), (-1,0,1.0), (0,1,-1.0), (0,-1,-1.0))
            j = loc_to_idx[(mod(x + dx, L), mod(y + dy, L))]
            A[i, j] += 0.25 * eta
        end
    end
    return A, coords
end

function compute_Cd_matrix(Gt_up::Matrix{Float64}, Gt_dn::Matrix{Float64}, A::Matrix{Float64})
    # Gt_s[i,j] = <c^dag_{i,s} c_{j,s}> = delta_{ij} - G_s[j,i]
    # C_d(x,y) = 0.5 * [ Gt_up .* (A*Gt_dn*A) + (Gt_up*A) .* (A*Gt_dn) + (A*Gt_up) .* (Gt_dn*A) + (A*Gt_up*A) .* Gt_dn ]
    AGu = A * Gt_up
    GuA = Gt_up * A
    AGuA = AGu * A
    AGd = A * Gt_dn
    GdA = Gt_dn * A
    AGdA = AGd * A
    return 0.5 .* (Gt_up .* AGdA .+ GuA .* AGd .+ AGu .* GdA .+ AGuA .* Gt_dn)
end

function run_dqmc_torus(L::Int, β::Float64; U=8.0, tp=-0.2, n_target=0.875, Δτ=0.1, N_therm=400, N_meas=2000, n_bins=10, n_stab=10, seed=12345)
    t0 = time()
    rng = Xoshiro(seed + L*1000 + round(Int, β*100))
    unit_cell = LU.UnitCell(lattice_vecs=[[1.0,0.0],[0.0,1.0]], basis_vecs=[[0.0,0.0]])
    lattice = LU.Lattice(L=[L,L], periodic=[true,true])
    mg = ModelGeometry(unit_cell, lattice)
    bpx = LU.Bond(orbitals=(1,1), displacement=[1,0]);  add_bond!(mg, bpx)
    bpy = LU.Bond(orbitals=(1,1), displacement=[0,1]);  add_bond!(mg, bpy)
    bd1 = LU.Bond(orbitals=(1,1), displacement=[1,1]);  add_bond!(mg, bd1)
    bd2 = LU.Bond(orbitals=(1,1), displacement=[1,-1]); add_bond!(mg, bd2)

    A, coords = build_dwave_A_from_lattice(unit_cell, lattice)
    N = L * L

    # Precompute hopping matrix K for kinetic energy: H_K = -t sum_<ij> - t' sum_<<ij>>
    Kmat = zeros(Float64, N, N)
    loc_to_idx = Dict(coords[i] => i for i in 1:N)
    for i in 1:N
        x, y = coords[i]
        for (dx, dy, val) in ((1,0,-1.0), (-1,0,-1.0), (0,1,-1.0), (0,-1,-1.0),
                              (1,1,-tp), (1,-1,-tp), (-1,1,-tp), (-1,-1,-tp))
            j = loc_to_idx[(mod(x + dx, L), mod(y + dy, L))]
            Kmat[i, j] += val
        end
    end

    # Distance buckets and Q_L mask
    r_cut = L / (2.0 * sqrt(2.0))
    dist_pairs = Dict{Float64, Vector{Tuple{Int,Int}}}()
    q_mask = falses(N, N)
    for i in 1:N, j in 1:N
        dx = min(abs(coords[i][1] - coords[j][1]), L - abs(coords[i][1] - coords[j][1]))
        dy = min(abs(coords[i][2] - coords[j][2]), L - abs(coords[i][2] - coords[j][2]))
        r = round(hypot(dx, dy); digits=4)
        push!(get!(dist_pairs, r, Tuple{Int,Int}[]), (i, j))
        if hypot(dx, dy) >= r_cut - 1e-12
            q_mask[i, j] = true
        end
    end
    r_keys = sort(collect(keys(dist_pairs)))

    # Initial mu guess from sign probe
    μ = -2.31
    tbm = TightBindingModel(model_geometry=mg, t_bonds=[bpx,bpy,bd1,bd2], t_mean=[1.0, 1.0, tp, tp], t_std=[0.,0.,0.,0.],
        ϵ_mean=[0.], ϵ_std=[0.], μ=μ)
    hm = HubbardModel(ph_sym_form=true, U_orbital=[1], U_mean=[U], U_std=[0.])
    tbp = TightBindingParameters(tight_binding_model=tbm, model_geometry=mg, rng=rng)
    hp = HubbardParameters(model_geometry=mg, hubbard_model=hm, rng=rng)
    hst = HubbardSpinHirschHST(β=β, Δτ=Δτ, hubbard_parameters=hp, rng=rng)
    tuner = mt.init_mutunerlogger(target_density=n_target, inverse_temperature=β, system_size=N,
        initial_chemical_potential=μ, complex_sign_problem=false)
    fpu = FermionPathIntegral(tight_binding_parameters=tbp, β=β, Δτ=Δτ, forced_complex_potential=false, forced_complex_kinetic=false)
    fpd = FermionPathIntegral(tight_binding_parameters=tbp, β=β, Δτ=Δτ, forced_complex_potential=false, forced_complex_kinetic=false)
    initialize!(fpu, fpd, hp); initialize!(fpu, fpd, hst)
    Bup = initialize_propagators(fpu, symmetric=false, checkerboard=false)
    Bdn = initialize_propagators(fpd, symmetric=false, checkerboard=false)
    fgu = dqmcf.FermionGreensCalculator(Bup, β, Δτ, n_stab)
    fgd = dqmcf.FermionGreensCalculator(Bdn, β, Δτ, n_stab)
    Gup = zeros(Float64, N, N); Gdn = zeros(Float64, N, N)
    logdetGup, sgndetGup = dqmcf.calculate_equaltime_greens!(Gup, fgu)
    logdetGdn, sgndetGdn = dqmcf.calculate_equaltime_greens!(Gdn, fgd)
    δG = 0.0; δθ = 0.0

    for sw in 1:N_therm
        (logdetGup, sgndetGup, logdetGdn, sgndetGdn) = update_chemical_potential!(
            Gup, logdetGup, sgndetGup, Gdn, logdetGdn, sgndetGdn;
            chemical_potential_tuner=tuner, tight_binding_parameters=tbp,
            fermion_path_integral_up=fpu, fermion_path_integral_dn=fpd,
            fermion_greens_calculator_up=fgu, fermion_greens_calculator_dn=fgd,
            Bup=Bup, Bdn=Bdn)
        (ar, logdetGup, sgndetGup, logdetGdn, sgndetGdn, δG, δθ) = local_updates!(
            Gup, logdetGup, sgndetGup, Gdn, logdetGdn, sgndetGdn, hst,
            fermion_path_integral_up=fpu, fermion_path_integral_dn=fpd,
            fermion_greens_calculator_up=fgu, fermion_greens_calculator_dn=fgd,
            Bup=Bup, Bdn=Bdn, δG_max=1e-6, δG=δG, δθ=δθ, rng=rng,
            update_stabilization_frequency=true)
    end

    # Fix mu after thermalization and measure in n_bins bins for jackknife errors
    sweeps_per_bin = div(N_meas, n_bins)
    bin_sgn = zeros(Float64, n_bins)
    bin_n = zeros(Float64, n_bins)
    bin_E = zeros(Float64, n_bins)
    bin_Spp = zeros(Float64, n_bins)
    bin_Gtu = [zeros(Float64, N, N) for _ in 1:n_bins]
    bin_Gtd = [zeros(Float64, N, N) for _ in 1:n_bins]
    bin_Cd  = [zeros(Float64, N, N) for _ in 1:n_bins]

    # Phase vector for (pi, pi) spin structure factor
    ph_pp = [((-1)^(coords[i][1] + coords[i][2])) for i in 1:N]

    Id = Matrix{Float64}(I, N, N)
    for b in 1:n_bins
        for sw in 1:sweeps_per_bin
            (ar, logdetGup, sgndetGup, logdetGdn, sgndetGdn, δG, δθ) = local_updates!(
                Gup, logdetGup, sgndetGup, Gdn, logdetGdn, sgndetGdn, hst,
                fermion_path_integral_up=fpu, fermion_path_integral_dn=fpd,
                fermion_greens_calculator_up=fgu, fermion_greens_calculator_dn=fgd,
                Bup=Bup, Bdn=Bdn, δG_max=1e-6, δG=δG, δθ=δθ, rng=rng,
                update_stabilization_frequency=false)
            s = Float64(sgndetGup * sgndetGdn)
            Gtu = Id .- transpose(Gup)
            Gtd = Id .- transpose(Gdn)

            n_cur = (tr(Gtu) + tr(Gtd)) / N
            # E/N = (sum K_ij (Gtu_ij + Gtd_ij) + U sum_i Gtu_ii Gtd_ii) / N
            E_kin = sum(Kmat .* (Gtu .+ Gtd))
            E_int = U * sum(diag(Gtu) .* diag(Gtd))
            E_cur = (E_kin + E_int) / N

            # <Sz_i Sz_j> = 0.25 * <(n_iu - n_id)(n_ju - n_jd)>
            # Using Wick in HS config s:
            # <n_is n_js> = Gts_ii Gts_jj + Gts_ij * G_s_ij (Wait: <c^d_i c_i c^d_j c_j> = Gts_ii Gts_jj + Gts_ij (delta_ij - Gts_ji) = Gts_ii Gts_jj + Gts_ij * G_s_ij)
            # So S_z(q=(pi,pi)) = (1/N) sum_{i,j} ph_i ph_j <Sz_i Sz_j>
            sz_i = 0.5 .* (diag(Gtu) .- diag(Gtd))
            Spp_disc = (dot(ph_pp, sz_i))^2
            # Connected part: 0.25 * sum_{i,j} ph_i ph_j (Gtu_ij Gup_ij + Gtd_ij Gdn_ij)
            # Note: Gup[i,j] = <c_i c^d_j> = delta_ij - Gtu[j,i]
            Spp_conn = 0.25 * (dot(ph_pp, (Gtu .* Gup) * ph_pp) + dot(ph_pp, (Gtd .* Gdn) * ph_pp))
            Spp_cur = (Spp_disc + Spp_conn) / N

            Cd_cur = compute_Cd_matrix(Gtu, Gtd, A)

            bin_sgn[b] += s
            bin_n[b] += s * n_cur
            bin_E[b] += s * E_cur
            bin_Spp[b] += s * Spp_cur
            bin_Gtu[b] .+= s .* Gtu
            bin_Gtd[b] .+= s .* Gtd
            bin_Cd[b]  .+= s .* Cd_cur
        end
        bin_sgn[b] /= sweeps_per_bin
        bin_n[b] /= sweeps_per_bin
        bin_E[b] /= sweeps_per_bin
        bin_Spp[b] /= sweeps_per_bin
        bin_Gtu[b] ./= sweeps_per_bin
        bin_Gtd[b] ./= sweeps_per_bin
        bin_Cd[b]  ./= sweeps_per_bin
    end

    # Jackknife over n_bins bins
    function eval_from_sums(s_sum, n_sum, E_sum, Spp_sum, Gtu_sum, Gtd_sum, Cd_sum)
        Gtu_avg = Gtu_sum ./ s_sum
        Gtd_avg = Gtd_sum ./ s_sum
        Cd_avg = Cd_sum ./ s_sum
        Cd_wick = compute_Cd_matrix(Gtu_avg, Gtd_avg, A)
        Cd_conn = Cd_avg .- Cd_wick
        P_L = mean(Cd_avg)
        P_L_conn = mean(Cd_conn)
        Q_L = mean(Cd_conn[q_mask])
        Cd_r = Dict{String, Float64}()
        Cd_conn_r = Dict{String, Float64}()
        for r in r_keys
            pairs = dist_pairs[r]
            Cd_r[string(r)] = mean(Cd_avg[i, j] for (i, j) in pairs)
            Cd_conn_r[string(r)] = mean(Cd_conn[i, j] for (i, j) in pairs)
        end
        return (n = n_sum / s_sum, E_per_site = E_sum / s_sum, S_pipi = Spp_sum / s_sum,
                P_L = P_L, P_L_conn = P_L_conn, Q_L = Q_L,
                Cd_r = Cd_r, Cd_conn_r = Cd_conn_r)
    end

    tot_s = sum(bin_sgn); tot_n = sum(bin_n); tot_E = sum(bin_E); tot_Spp = sum(bin_Spp)
    tot_Gtu = sum(bin_Gtu); tot_Gtd = sum(bin_Gtd); tot_Cd = sum(bin_Cd)
    full = eval_from_sums(tot_s, tot_n, tot_E, tot_Spp, tot_Gtu, tot_Gtd, tot_Cd)

    jk = [eval_from_sums(tot_s - bin_sgn[b], tot_n - bin_n[b], tot_E - bin_E[b], tot_Spp - bin_Spp[b],
                         tot_Gtu .- bin_Gtu[b], tot_Gtd .- bin_Gtd[b], tot_Cd .- bin_Cd[b]) for b in 1:n_bins]

    jk_err(vals) = sqrt((n_bins - 1) / n_bins * sum((v - mean(vals))^2 for v in vals))

    sgn_mean = mean(bin_sgn)
    sgn_err = std(bin_sgn) / sqrt(n_bins)

    Cd_by_r = Dict{String, Any}()
    for r in r_keys
        rk = string(r)
        Cd_by_r[rk] = Dict(
            "Cd" => full.Cd_r[rk],
            "Cd_err" => jk_err([x.Cd_r[rk] for x in jk]),
            "Cd_conn" => full.Cd_conn_r[rk],
            "Cd_conn_err" => jk_err([x.Cd_conn_r[rk] for x in jk]),
            "count" => length(dist_pairs[r]),
        )
    end

    dt = time() - t0
    rec = Dict(
        "Lx" => L, "Ly" => L, "beta" => β, "U" => U, "tp" => tp, "dtau" => Δτ,
        "N_therm" => N_therm, "N_meas" => N_meas, "n_bins" => n_bins, "mu" => tbp.μ,
        "sgn" => sgn_mean, "sgn_err" => sgn_err,
        "n" => full.n, "n_err" => jk_err([x.n for x in jk]),
        "E_per_site" => full.E_per_site, "E_per_site_err" => jk_err([x.E_per_site for x in jk]),
        "S_pipi" => full.S_pipi, "S_pipi_err" => jk_err([x.S_pipi for x in jk]),
        "P_L" => full.P_L, "P_L_err" => jk_err([x.P_L for x in jk]),
        "P_L_conn" => full.P_L_conn, "P_L_conn_err" => jk_err([x.P_L_conn for x in jk]),
        "Q_L" => full.Q_L, "Q_L_err" => jk_err([x.Q_L for x in jk]),
        "Cd_by_r" => Cd_by_r,
        "time_s" => dt,
    )
    @printf("L=%dx%d beta=%.1f mu=%.3f <sgn>=%.4f+-%.4f <n>=%.4f+-%.4f E/N=%.5f+-%.5f P_L=%.5e+-%.2e Q_L=%.5e+-%.2e S(pi,pi)=%.4f dt=%.1fs
",
            L, L, β, tbp.μ, sgn_mean, sgn_err, rec["n"], rec["n_err"], rec["E_per_site"], rec["E_per_site_err"],
            rec["P_L"], rec["P_L_err"], rec["Q_L"], rec["Q_L_err"], rec["S_pipi"], dt)
    flush(stdout)
    return rec
end

println("=== PC-4354 H15 DQMC FINITE-T TORUS BENCHMARK (U=8, t'=-0.2, n=7/8) ===")
flush(stdout)
results = Any[]
# Quick U=0 sanity check: Q_L and P_L_conn must be identically 0!
u0_rec = run_dqmc_torus(4, 2.0; U=0.0, tp=-0.2, N_therm=50, N_meas=200, n_bins=5)
println("U=0 sanity check: max|P_L_conn|=", abs(u0_rec["P_L_conn"]), " max|Q_L|=", abs(u0_rec["Q_L"]))
flush(stdout)

for (L, β, N_meas) in ((4, 2.0, 2000), (4, 3.0, 3000), (8, 2.0, 2000), (8, 3.0, 3000))
    push!(results, run_dqmc_torus(L, β; U=8.0, tp=-0.2, N_therm=400, N_meas=N_meas, n_bins=10))
end

out_path = "/workspace/pc4354-h15/results/dqmc_tori_U8_tp-0.2.json"
open(out_path, "w") do f
    write(f, to_json(Dict("u0_sanity" => u0_rec, "records" => results)))
end
println("Saved ", out_path)
