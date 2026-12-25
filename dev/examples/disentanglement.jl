using Wannier
using Wannier.Datasets

model = read_w90(dataset"Si2/Si2")

U = localize(model);

write_amn("si2.dis.amn", U)

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
