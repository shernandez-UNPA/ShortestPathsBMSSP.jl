# Harness de las fases 2 y 4: BM-WC y BM-Opt contra los mejores Dijkstra de la fase 1.
#
# Uso (mismos argumentos que bench/correr.jl):
#   julia --project=. bench/correr_bmssp.jl FAMILIA EXPONENTES ORIGENES REPS SALIDA.csv
#
# Usa las mismas instancias (semillas) y los mismos orígenes que la fase 1,
# así que las corridas son comparables por par (instancia, origen).
#
# Como en Castro et al., la preparación de BMSSP (quitar arcos paralelos y
# reservar las colas de cada nivel) queda fuera de la medición; se cronometra
# solo la consulta. Dijkstra sí incluye la reserva de su arreglo de distancias.

using ShortestPathsBMSSP
using ShortestPathsBMSSP: admite
using Random
using Printf

include(joinpath(@__DIR__, "instancias.jl"))

const VARIANTES = (DJ_B, DJ_4, DJ_8, DJ_R)

mismas(a::Vector{Int64}, b::Vector{Int64}) = a == b
mismas(a::Vector{Float64}, b::Vector{Float64}) =
    all(i -> (a[i] == b[i]) || (isfinite(a[i]) && isapprox(a[i], b[i]; rtol = 1e-9)), eachindex(a))

function mediana(xs)
    s = sort(xs)
    n = length(s)
    return isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2
end

const ENCABEZADO = "familia,n,m,variante,origen,rep,tiempo_ms,gc_ms,bytes,relajaciones," *
                   "inserciones,extracciones,llamadas,casos_base,findpivots,anteposiciones,divisiones,selecciones"

function fila(io, fam, g, var, s, rep, r, est::Estadisticas)
    @printf(io, "%s,%d,%d,%s,%d,%d,%.4f,%.4f,%d,%d,%d,%d,0,0,0,0,0,0\n",
            fam, nv(g), ne(g), var, s, rep, r.time * 1e3, r.gctime * 1e3, r.bytes,
            est.relajaciones, est.inserciones, est.extracciones)
end
function fila(io, fam, g, var, s, rep, r, est::EstadisticasBMSSP)
    @printf(io, "%s,%d,%d,%s,%d,%d,%.4f,%.4f,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
            fam, nv(g), ne(g), var, s, rep, r.time * 1e3, r.gctime * 1e3, r.bytes,
            est.relajaciones, est.inserciones, est.extracciones, est.llamadas, est.casos_base,
            est.findpivots, est.anteposiciones, est.divisiones, est.selecciones)
end

function medir(io, fam, g, origenes, reps)
    P = PreparadoBMSSP(g)                       # fuera de la medición
    Q = PreparadoBMSSPOpt(g)
    djs = [v for v in VARIANTES if admite(v, eltype(g))]

    for s in origenes                           # corrección antes de medir
        ref = first(dijkstra(g, s, DJ_B))
        mismas(first(bmssp!(P, s)), ref) || error("BM-WC difiere de DJ-B en $fam, origen $s")
        mismas(first(bmssp_opt!(Q, s)), ref) || error("BM-Opt difiere de DJ-B en $fam, origen $s")
    end

    tiempos = Dict{String,Vector{Float64}}()
    for s in origenes, rep in 1:reps
        tareas = vcat([("BM-WC", :wc), ("BM-Opt", :opt)], [(nombre(v), v) for v in djs])
        for (nom, v) in shuffle(tareas)
            GC.gc(false)
            r = v === :wc ? (@timed bmssp!(P, s)) : v === :opt ? (@timed bmssp_opt!(Q, s)) : (@timed dijkstra(g, s, v))
            push!(get!(tiempos, nom, Float64[]), r.time * 1e3)
            fila(io, fam, g, nom, s, rep, r, r.value[2])
        end
        flush(io)
    end

    bm = mediana(tiempos["BM-Opt"])
    @printf("  %-6s n=%-10d BM-WC %10.1f ms  BM-Opt %10.1f ms\n", fam, nv(g), mediana(tiempos["BM-WC"]), bm)
    for v in djs
        t = mediana(tiempos[nombre(v)])
        @printf("    %-6s %10.1f ms   BM-Opt es %5.2f× más lento\n", nombre(v), t, bm / t)
    end
end

function main(args)
    length(args) == 5 || (println(read(@__FILE__, String)[1:500]); return)
    familia, rango, norig, nreps, salida = args
    norig = parse(Int, norig)
    nreps = parse(Int, nreps)

    for fam in ("d3", "d3int")                  # calentamiento
        _, g = instancia(fam, 8)
        bmssp!(PreparadoBMSSP(g), 1)
        bmssp_opt!(PreparadoBMSSPOpt(g), 1)
        foreach(v -> admite(v, eltype(g)) && dijkstra(g, 1, v), VARIANTES)
    end

    open(salida, "w") do io
        println(io, ENCABEZADO)
        if endswith(familia, ".gr")
            g = leer_dimacs(familia)
            medir(io, basename(familia), g, elegir_origenes(g, norig, 1), nreps)
        else
            for k in eval(Meta.parse(rango))
                fam, g = instancia(familia, k)
                medir(io, fam, g, elegir_origenes(g, norig, 1000 + k), nreps)
                GC.gc()
            end
        end
    end
    println("Resultados en $salida")
end

main(ARGS)
