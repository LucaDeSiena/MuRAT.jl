# Topography for the figures, package extension loaded with
# `using GeophysicalModelGenerator`. Adds the method `MuRAT.murat_topography`, called
# by `run_murat` and `murat_plot` when the input has `topography = true`.
module MuratGMGExt

using MuRAT
using GeophysicalModelGenerator: import_topo

"""
    MuRAT.murat_topography(input::MuratInput) -> GeoData

Downloads the topography (km) over the grid limits `origin`/`ending` plus
`topographyMargin` degrees on each side, from the GMT data server
(`topographyFile`, e.g. `"@earth_relief_15s"`), with GeophysicalModelGenerator
`import_topo`. Tiles are cached, so a second run over the same region does not
download them again.
"""
function MuRAT.murat_topography(input::MuRAT.MuratInput)
    dm = input.topographyMargin
    lonlim = sort([input.origin[2], input.ending[2]]) .+ [-dm, dm]
    latlim = sort([input.origin[1], input.ending[1]]) .+ [-dm, dm]
    return import_topo(lon = lonlim, lat = latlim, file = input.topographyFile)
end

end
