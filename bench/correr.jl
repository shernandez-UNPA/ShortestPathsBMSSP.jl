# Harness de la fase 1: compara las variantes de Dijkstra (P1).
#
# Uso:
#   julia --project=. bench/correr.jl FAMILIA EXPONENTES ORIGENES REPS SALIDA.csv
#
#   FAMILIA     d3 | h3 | d3int | h3int | gridED | gridR | ruta/al/archivo.gr
#   EXPONENTES  rango de log2(n), p. ej. 10:2:20  (ignorado para .gr)
#   ORIGENES    cantidad de orígenes aleatorios por instancia (p. ej. 20)
#   REPS        repeticiones por origen (p. ej. 5)
#
# Ejemplos:
#   julia --project=. bench/correr.jl d3int 10:2:20 20 5 d3int.csv
#   julia --project=. bench/correr.jl gridR 10:2:22 20 5 gridR.csv
#   julia --project=. bench/correr.jl USA-road-t.NY.gr 0 20 5 ny.csv
#
# Antes de medir, verifica que todas las variantes den las mismas distancias.
# Para corridas finales: un solo núcleo (`taskset -c 2 julia ...`), sin turbo
# y con la máquina sin otra carga.

using ShortestPathsBMSSP
using ShortestPathsBMSSP: admite
using Random
using Printf

include(joinpath(@__DIR__, "instancias.jl"))

# Comparación tolerante para reales (caminos empatados con distinto redondeo).
mismas(a::Vector{Int64}, b::Vector{Int64}) = a == b
mismas(a::Vector{Float64}, b::Vector{Float64}) =
    all(i -> (a[i] == b[i]) || (isfinite(a[i]) && isapprox(a[i], b[i]; rtol = 1e-12)), eachindex(a))

function mediana(xs)
    s = sort(xs)
    n = length(s)
    return isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2
end

function medir(io, nombre_fam, g, origenes, reps)
    variantes = [v for v in VARIANTES_DIJKSTRA if admite(v, eltype(g))]

    # Corrección antes de medir.
    for s in origenes
        ref = first(dijkstra(g, s, DJ_B))
        for v in variantes
            mismas(first(dijkstra(g, s, v)), ref) ||
                error("$(nombre(v)) difiere de DJ-B en $nombre_fam, origen $s")
        end
    end

    tiempos = Dict(nombre(v) => Float64[] for v in variantes)
    for s in origenes, rep in 1:reps
        for v in shuffle(variantes)            # orden aleatorio: evita sesgos de caché
            GC.gc(false)
            r = @timed dijkstra(g, s, v)
            est = r.value[2]
            ms = r.time * 1e3
            push!(tiempos[nombre(v)], ms)
            @printf(io, "%s,%d,%d,%s,%d,%d,%.4f,%.4f,%d,%d,%d,%d,%d,%d\n",
                    nombre_fam, nv(g), ne(g), nombre(v), s, rep, ms, r.gctime * 1e3, r.bytes,
                    est.inserciones, est.extracciones, est.decrementos, est.relajaciones, est.mejoras)
        end
        flush(io)
    end

    base = mediana(tiempos["DJ-B"])
    @printf("  %-6s n=%-10d m=%-10d\n", nombre_fam, nv(g), ne(g))
    for v in variantes
        t = mediana(tiempos[nombre(v)])
        @printf("    %-7s mediana %10.3f ms   vs DJ-B %5.2f×\n", nombre(v), t, base / t)
    end
end

function main(args)
    length(args) == 5 || (println(read(@__FILE__, String)[1:600]); return)
    familia, rango, norig, nreps, salida = args
    norig = parse(Int, norig)
    nreps = parse(Int, nreps)

    # Calentamiento: compila todas las variantes antes de medir nada.
    for fam in ("d3", "d3int")
        _, g = instancia(fam, 8)
        foreach(v -> admite(v, eltype(g)) && dijkstra(g, 1, v), VARIANTES_DIJKSTRA)
    end

    open(salida, "w") do io
        println(io, "familia,n,m,variante,origen,rep,tiempo_ms,gc_ms,bytes,",
                    "inserciones,extracciones,decrementos,relajaciones,mejoras")
        if endswith(familia, ".gr")
            g = leer_dimacs(familia)
            medir(io, basename(familia), g, elegir_origenes(g, norig, 1), nreps)
        else
            r = eval(Meta.parse(rango))
            for k in r
                fam, g = instancia(familia, k)
                medir(io, fam, g, elegir_origenes(g, norig, 1000 + k), nreps)
            end
        end
    end
    println("Resultados en $salida")
end

main(ARGS)
