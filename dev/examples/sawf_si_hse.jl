using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
using TOML

prefix = dataset"Si2_hse/Si2"
prefix_full_acc = dataset"Si2_hse/diago_full_acc/Si2"
reference_dir = dataset"Si2_hse/reference"
readdir(dataset"Si2_hse")

# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
noise_table = read_table(joinpath(reference_dir, "table_noise.csv"))
cleaning_table = read_table(joinpath(reference_dir, "table_cleaning.csv"))
summary = TOML.parsefile(joinpath(reference_dir, "summary.toml"))

sm_raw = read_w90_ibz(prefix; clean_representations = false)

symops = symmetry_operations(sm_raw)
sizes = (;
    n_bands = n_bands(sm_raw), n_wannier = n_wannier(sm_raw),
    n_kpoints_fbz = n_kpoints_fbz(sm_raw), n_kpoints_ibz = n_kpoints(sm_raw),
    n_symmetry_operations = length(symops),
    n_antiunitary = count(g -> g.time_reversal, symops),
)
for (key, value) in pairs(sizes)
    @printf("%-22s %4d   reference %4d\n", key, value, summary[String(key)])
end

function noise_residuals(prefix)
    isym = read_isym("$prefix.isym")
    δd = littlegroup_unitarity_residual(isym.littlegroup_reps, read_eig("$prefix.ieig"))
    δM = overlap_hermiticity_residual(read_w90_ibz(prefix; clean_representations = false))
    return δd, δM
end
noise = (; default = noise_residuals(prefix), diago_full_acc = noise_residuals(prefix_full_acc))
@printf("%-15s %12s %10s %12s %10s\n", "", "d unitarity", "reference", "Hermiticity", "reference")
for (row, key) in enumerate(keys(noise))
    δd, δM = noise[key]
    @printf(
        "%-15s %12.2e %10.2e %12.2e %10.2e\n", key, δd, noise_table.max_d_unitarity_residual[row],
        δM, noise_table.max_overlap_hermiticity_residual[row]
    )
end

covariant_bands = sm_raw.constraint.projector.covariant_bands
fbz2ibz = sm_raw.constraint.kpoint_stars.fbz2ibz
bands_below_15 = [intersect(findall(covariant_bands[first(p)]), 1:14) for p in fbz2ibz]
overlap_hermiticity_residual(Wannier.Model(sm_raw); bands = bands_below_15)

isym = read_isym("$prefix.isym")
eigenvalues_ibz = read_eig("$prefix.ieig")
clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues_ibz)
littlegroup_unitarity_residual(isym.littlegroup_reps, eigenvalues_ibz)

sm_clean = read_w90_ibz(prefix)
overlap_hermiticity_residual(sm_clean)

probe = read_u_mat(joinpath(reference_dir, "probe_u_ibz.mat")).U

function cleaning_diagnostics(sm, X)
    PX = project_covariant(X, sm.constraint)
    idempotence = norm(project_covariant(PX, sm.constraint) - PX)
    reference = Problem(sm, MarzariVanderbilt(), SymmetricXYLayout(); evaluation = FBZEvaluation())
    factorized = Problem(sm, MarzariVanderbilt(), SymmetricXYLayout(); evaluation = IBZEvaluation())
    x = initial_variables(factorized)
    G_reference, G_factorized = zero(x), zero(x)
    Ω_reference = objective_and_gradient!(G_reference, reference, x)
    Ω_factorized = objective_and_gradient!(G_factorized, factorized, x)
    return (;
        projector_idempotence_residual = idempotence,
        spread_mismatch_A2 = abs(Ω_reference - Ω_factorized),
        relative_gradient_mismatch = norm(G_reference - G_factorized) / norm(G_reference),
    )
end
diagnostics = (; raw = cleaning_diagnostics(sm_raw, probe), clean = cleaning_diagnostics(sm_clean, probe))

@printf("%-34s %10s %10s %10s %10s\n", "", "raw", "reference", "clean", "reference")
for name in keys(diagnostics.raw)
    @printf(
        "%-34s %10.2e %10.2e %10.2e %10.2e\n", name,
        diagnostics.raw[name], getproperty(cleaning_table, name)[1],
        diagnostics.clean[name], getproperty(cleaning_table, name)[2]
    )
end

@printf(
    "raw   %.2e\nclean %.2e\n",
    covariance_residual(sm_raw.gauges, sm_raw), covariance_residual(sm_clean.gauges, sm_clean)
)

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
