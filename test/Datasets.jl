@testitem "WANNIER_DATASETS_DIR resolves datasets locally" begin
    using Wannier.Datasets

    root = mktempdir()
    mkpath(joinpath(root, "Si2"))
    touch(joinpath(root, "Si2", "Si2.win"))

    withenv("WANNIER_DATASETS_DIR" => root) do
        @test dataset"Si2" == joinpath(root, "Si2")
        @test dataset"Si2/Si2.win" == joinpath(root, "Si2", "Si2.win")
        @test dataset"Si2/Si2" == joinpath(root, "Si2", "Si2")   # a file prefix
        @test_throws ArgumentError Wannier.Datasets.dataset_path("Missing/Missing.win")
        listing = mktemp() do path, io
            redirect_stdout(io) do
                show_dataset("Si2")
            end
            close(io)
            read(path, String)
        end
        @test occursin("Si2.win", listing)
        @test occursin("0 directories, 1 file", listing)
    end

    # unset or empty: the artifact
    for value in (nothing, "")
        withenv("WANNIER_DATASETS_DIR" => value) do
            @test dataset"Si2" != joinpath(root, "Si2")
            @test isfile(dataset"Si2/Si2.win")
        end
    end
end
