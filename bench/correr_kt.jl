# Harness del ajuste de parámetros (BM-kt): BM-Opt con los parámetros de
# Duan et al. contra BM-Tuned (k = 3, t = ⌊log^{2/3} n⌋ + 1) y los Dijkstra.
#
# Uso: julia --project=. bench/correr_kt.jl FAMILIA EXPONENTES ORIGENES REPS SALIDA.csv

using ShortestPathsBMSSP
using ShortestPathsBMSSP: admite
using Random
using Printf

include(joinpath(@__DIR__, "instancias.jl"))

const DJS = (DJ_B, DJ_4, DJ_8, DJ_R)

"Parámetros de BM-Tuned: k = 3 y un t una unidad mayor que el de Duan et al."
parametros_tuned(n) = (3, floor(Int, log2(max(n, 2))^(2 / 3)) + 1)

mediana(xs) = (s = sort(xs); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2)

function medir(io, fam, g, origenes, reps)
    P = PreparadoBMSSPOpt(g)
    k, t = parametros_tuned(nv(g))
    Q = PreparadoBMSSPOpt(g; k, t)
    djs = [v for v in DJS if admite(v, eltype(g))]
    for s in origenes
        ref = first(dijkstra(g, s, DJ_4))
        d1 = first(bmssp_opt!(P, s)); d2 = first(bmssp_opt!(Q, s))
        (d1 == ref || all(i -> d1[i] == ref[i] || isapprox(d1[i], ref[i]; rtol = 1e-9), eachindex(ref))) || error("BM-Opt difiere")
        (d2 == ref || all(i -> d2[i] == ref[i] || isapprox(d2[i], ref[i]; rtol = 1e-9), eachindex(ref))) || error("BM-Tuned difiere")
    end
    tiempos = Dict{String,Vector{Float64}}()
    for s in origenes, rep in 1:reps
        tareas = vcat([("BM-Opt", :opt), ("BM-Tuned", :tuned)], [(nombre(v), v) for v in djs])
        for (nom, v) in shuffle(tareas)
            GC.gc(false)
            r = v === :opt ? (@timed bmssp_opt!(P, s)) : v === :tuned ? (@timed bmssp_opt!(Q, s)) : (@timed dijkstra(g, s, v))
            push!(get!(tiempos, nom, Float64[]), r.time * 1e3)
            @printf(io, "%s,%d,%d,%s,%d,%d,%d,%d,%d,%.4f\n", fam, nv(g), ne(g), nom, s, rep,
                    v === :opt ? P.k : v === :tuned ? k : 0, v === :opt ? P.t : v === :tuned ? t : 0,
                    v === :opt ? P.l : v === :tuned ? Q.l : 0, r.time * 1e3)
        end
        flush(io)
    end
    @printf("  %-6s n=%-10d BM-Opt (k=%d,t=%d,l=%d) %8.1f ms | BM-Tuned (k=%d,t=%d,l=%d) %8.1f ms | mejora %.2f×\n",
            fam, nv(g), P.k, P.t, P.l, mediana(tiempos["BM-Opt"]), k, t, Q.l, mediana(tiempos["BM-Tuned"]),
            mediana(tiempos["BM-Opt"]) / mediana(tiempos["BM-Tuned"]))
end

function main(args)
    length(args) == 5 || (println(read(@__FILE__, String)[1:400]); return)
    familia, rango, norig, nreps, salida = args
    norig = parse(Int, norig); nreps = parse(Int, nreps)
    for fam in ("d3", "d3int")
        _, g = instancia(fam, 8)
        bmssp_opt!(PreparadoBMSSPOpt(g), 1); bmssp_opt!(PreparadoBMSSPOpt(g; k = 3, t = 4), 1)
        foreach(v -> admite(v, eltype(g)) && dijkstra(g, 1, v), DJS)
    end
    open(salida, "w") do io
        println(io, "familia,n,m,variante,origen,rep,k,t,l,tiempo_ms")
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
