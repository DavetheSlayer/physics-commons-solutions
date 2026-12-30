# Quick DQMC sign-problem probe for PC-4354 H15 (U=8, t'=-0.2, n=7/8) on LxL periodic tori
using SmoQyDQMC
import SmoQyDQMC.LatticeUtilities as LU
import SmoQyDQMC.JDQMCFramework as dqmcf
import SmoQyDQMC.MuTuner as mt
using LinearAlgebra, Random, Printf, Statistics

function probe_sign(L::Int, β::Float64; U=8.0, tp=-0.2, n_target=0.875, Δτ=0.1, N_therm=250, N_meas=500, n_stab=10)
    t0 = time()
    rng = Xoshiro(12345 + L*100 + round(Int, β*10))
    unit_cell = LU.UnitCell(lattice_vecs=[[1.0,0.0],[0.0,1.0]], basis_vecs=[[0.0,0.0]])
    lattice = LU.Lattice(L=[L,L], periodic=[true,true])
    mg = ModelGeometry(unit_cell, lattice)
    bpx = LU.Bond(orbitals=(1,1), displacement=[1,0]);  add_bond!(mg, bpx)
    bpy = LU.Bond(orbitals=(1,1), displacement=[0,1]);  add_bond!(mg, bpy)
    bd1 = LU.Bond(orbitals=(1,1), displacement=[1,1]);  add_bond!(mg, bd1)
    bd2 = LU.Bond(orbitals=(1,1), displacement=[1,-1]); add_bond!(mg, bd2)
    μ = -1.6
    tbm = TightBindingModel(model_geometry=mg, t_bonds=[bpx,bpy,bd1,bd2], t_mean=[1.0, 1.0, tp, tp], t_std=[0.,0.,0.,0.],
        ϵ_mean=[0.], ϵ_std=[0.], μ=μ)
    hm = HubbardModel(ph_sym_form=true, U_orbital=[1], U_mean=[U], U_std=[0.])
    tbp = TightBindingParameters(tight_binding_model=tbm, model_geometry=mg, rng=rng)
    hp = HubbardParameters(model_geometry=mg, hubbard_model=hm, rng=rng)
    hst = HubbardSpinHirschHST(β=β, Δτ=Δτ, hubbard_parameters=hp, rng=rng)
    tuner = mt.init_mutunerlogger(target_density=n_target, inverse_temperature=β, system_size=L*L,
        initial_chemical_potential=μ, complex_sign_problem=false)
    fpu = FermionPathIntegral(tight_binding_parameters=tbp, β=β, Δτ=Δτ, forced_complex_potential=false, forced_complex_kinetic=false)
    fpd = FermionPathIntegral(tight_binding_parameters=tbp, β=β, Δτ=Δτ, forced_complex_potential=false, forced_complex_kinetic=false)
    initialize!(fpu, fpd, hp); initialize!(fpu, fpd, hst)
    Bup = initialize_propagators(fpu, symmetric=false, checkerboard=false)
    Bdn = initialize_propagators(fpd, symmetric=false, checkerboard=false)
    fgu = dqmcf.FermionGreensCalculator(Bup, β, Δτ, n_stab)
    fgd = dqmcf.FermionGreensCalculator(Bdn, β, Δτ, n_stab)
    Gup = zeros(Float64, L*L, L*L); Gdn = zeros(Float64, L*L, L*L)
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

    signs = Float64[]
    dens_num = Float64[]
    for sw in 1:N_meas
        (ar, logdetGup, sgndetGup, logdetGdn, sgndetGdn, δG, δθ) = local_updates!(
            Gup, logdetGup, sgndetGup, Gdn, logdetGdn, sgndetGdn, hst,
            fermion_path_integral_up=fpu, fermion_path_integral_dn=fpd,
            fermion_greens_calculator_up=fgu, fermion_greens_calculator_dn=fgd,
            Bup=Bup, Bdn=Bdn, δG_max=1e-6, δG=δG, δθ=δθ, rng=rng,
            update_stabilization_frequency=false)
        s = Float64(sgndetGup * sgndetGdn)
        n_cur = 2.0 - mean(diag(Gup)) - mean(diag(Gdn))
        push!(signs, s)
        push!(dens_num, s * n_cur)
    end
    mean_s = mean(signs)
    err_s = std(signs) / sqrt(length(signs))
    mean_n = abs(mean_s) > 1e-6 ? mean(dens_num) / mean_s : NaN
    @printf("L=%dx%d beta=%.1f mu=%.3f <sgn>=%.4f+-%.4f <n>=%.4f dt=%.1fs\n",
            L, L, β, tbp.μ, mean_s, err_s, mean_n, time()-t0)
    flush(stdout)
end

println("=== DQMC SIGN PROBE (U=8, t'=-0.2, target n=0.875, dtau=0.1) ===")
flush(stdout)
for L in (4, 8)
    for β in (2.0, 3.0, 4.0, 5.0, 6.0)
        probe_sign(L, β)
    end
end
println("=== DQMC PROBE DONE ===")
