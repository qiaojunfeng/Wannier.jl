module WannierCLI

import Wannier

# Crystalline and Spglib are loaded only for the commands that need the
# symmetry extension of Wannier.jl, so that the others start without them
_load_symmetry() = @eval import Crystalline, Spglib

function (@main)(args)
    Wannier.Tools.SYMMETRY_LOADER[] = _load_symmetry
    return Wannier.Tools.main(args)
end

end
