"""
    ShortestPathsBMSSP

Estudio experimental de caminos mínimos desde un origen: variantes de Dijkstra
(fase 1) y, más adelante, BMSSP (Duan et al., STOC 2025) y variantes híbridas.

Sin dependencias externas: solo la biblioteca estándar de Julia.
"""
module ShortestPathsBMSSP

using Random

include("grafo.jl")
include("heaps.jl")
include("dijkstra.jl")
include("generadores.jl")
include("dimacs.jl")
include("referencia.jl")
include("bmssp.jl")
include("bmssp_opt.jl")

export GrafoCSR, nv, ne, vecinos
export DijkstraPerezoso, DijkstraBinarioIndexado, DijkstraPairing, DijkstraRadix
export DJ_B, DJ_Bdk, DJ_4, DJ_8, DJ_P, DJ_R, VARIANTES_DIJKSTRA, nombre
export DJ_Bp, DJ_4p, DJ_8p, DJ_Rp, VARIANTES_PARES
export dijkstra, Estadisticas
export aleatorio_d3, aleatorio_h3, grilla, leer_dimacs
export bellman_ford
export PreparadoBMSSP, bmssp!, bmssp, EstadisticasBMSSP
export PreparadoBMSSPOpt, bmssp_opt!

end
