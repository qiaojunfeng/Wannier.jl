using Wannier
using Wannier.Datasets
using Wannier: Vec3

model = read_w90(dataset"Si2/Si2")

U = localize(model);

(; lattice, atom_positions) = model.crystal
distances, indices, translations = find_neighbors(lattice, atom_positions, 5, atom_positions[1])

distances[2:5]

bond_centers = map(zip(indices[2:5], translations[2:5])) do (i, t)
    Vec3(lattice * (atom_positions[1] + atom_positions[i] + t) / 2)
end

r0 = [bond_centers; bond_centers]

λ = 1.0

U1 = localize(model, ConstrainedCenters(MarzariVanderbilt(), r0, λ); show_every = 50);

spread(model, U1)

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
