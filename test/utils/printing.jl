@testitem "truncate_table_rows" begin
    table(n) = sprint() do io
        Wannier.show_indexed_table(io, ["x"], [string.(1:n)]; indent = "    ")
    end
    short = table(15)
    @test Wannier.truncate_table_rows(short) == short

    long = table(120)
    lines = split(rstrip(Wannier.truncate_table_rows(long)), '\n')
    @test length(lines) == 1 + 10 + 1 + 5
    @test lines[1] == split(long, '\n')[1]
    @test lines[2:11] == split(long, '\n')[2:11]
    # the gap sits in the index column, which is as wide as the last index
    @test lines[12] == "      ⋮"
    @test lines[13] == "    116  116"
    @test lines[end] == "    120  120"
    @test length(split(rstrip(Wannier.truncate_table_rows(long; head = 2, tail = 1)), '\n')) == 1 + 2 + 1 + 1
end
