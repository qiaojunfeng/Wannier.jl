@testitem "interpolate does not depend on the thread count" begin
    using Serialization
    # the same interpolation in this process and in a child with another
    # thread count; each thread interpolates its own block of kpoints. Equal
    # up to rounding, not bitwise: the batch width and the BLAS threads of the
    # Fourier sum change with the thread count
    code = raw"""
    using Wannier, Wannier.Datasets
    function threading_results()
        model = read_w90(dataset"Fe_soc_coarse/Fe"; chk = dataset"Fe_soc_coarse/outputs/Fe.chk")
        εF = read_win(dataset"Fe_soc_coarse/Fe.win")["fermi_energy"]
        tb = TightBindingModel(
            model;
            operators = (;
                berry_connection = BerryConnection(; imlog_diag = false),
                hamiltonian_position = HamiltonianPosition(),
                position_hamiltonian_position = PositionHamiltonianPosition(read_uHu(dataset"Fe_soc_coarse/Fe.uHu").uHu),
                spin = BlochOperator(read_spn(dataset"Fe_soc_coarse/Fe.spn")),
            ),
            Rspace_scheme = MinimumDistance(),
        )
        observables = (
            BandEnergy(), BandVelocity(), BerryCurvature(εF),
            OrbitalMagnetization(εF), SpinExpectation([0.0, 0.0, 1.0]),
        )
        # 7 kpoints split unevenly over both thread counts
        few = interpolate(tb, observables, Wannier.uniform_kpoints([1, 1, 7]))
        many = interpolate(tb, BandEnergy(), Wannier.uniform_kpoints([4, 4, 4]))
        return (; few, many)
    end
    """
    include_string(@__MODULE__, code)
    here = threading_results()

    child_threads = Threads.nthreads() == 3 ? 2 : 3
    out = tempname()
    script = code * "\nusing Serialization; serialize(ARGS[1], threading_results())"
    julia = `$(Base.julia_cmd()) --project=$(Base.active_project()) -t $child_threads`
    run(`$julia -e $script $out`)
    there = deserialize(out)
    rm(out)

    for name in (:few, :many)
        @test keys(here[name]) == keys(there[name])
        for key in keys(here[name])
            @test isapprox(here[name][key], there[name][key]; rtol = 1.0e-12, atol = 1.0e-12)
        end
    end
end
