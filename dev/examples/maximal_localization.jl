using Wannier
using Wannier.Datasets

show_dataset("Si2_valence"; maxfiles = 6)

dataset"Si2_valence"

open(dataset"Si2_valence/Si2_valence.win") do io
    for i in 1:5
        println(readline(io))
    end
end

model = read_w90(dataset"Si2_valence/Si2_valence")

U = localize(model; show_every = 2);

model.gauges .= U;

write_amn("Si2.maxloc.amn", U)

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
