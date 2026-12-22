# Validación cruzada, lado Julia (Sec. 5.3 del artículo).
# Exporta las instancias a .gr en el directorio actual y mide BM-WC y DJ-B
# (media de REPS repeticiones por origen, igual que el driver C++).
# Uso, desde la raíz del repositorio:
#   julia --project=. bench/cruzada_julia.jl
# Después: python3 bench/cruzada_cpp.py (con el binario del C++ compilado).
using ShortestPathsBMSSP, Random, Printf
include(joinpath(@__DIR__, "instancias.jl"))
function escribir_gr(g, ruta)
    open(ruta, "w") do io
        println(io, "p sp $(nv(g)) $(ne(g))")
        for u in 1:nv(g), k in vecinos(g, u)
            println(io, "a $u $(g.destinos[k]) $(g.pesos[k])")
        end
    end
end
checksum(d) = sum(x == typemax(Int64) ? typemax(Int64) ÷ 10 : x for x in d)
const REPS = 3
casos = [(f, k) for f in ("d3int", "h3int", "gridR") for k in (14, 16, 18, 20, 22)]
open("julia.csv", "w") do io
    println(io, "instancia,n,origen,alg,tiempo_us,checksum")
    # incluye la red NY del repositorio de Castro et al.
    lista = [(basename(f), leer_dimacs(f)) for f in [joinpath(@__DIR__, "..", "instancias", "USA-road-t.NY.gr")]]
    for (f, k) in casos
        nom, g = instancia(f, k)
        ruta = "$(nom)_$(k).gr"
        escribir_gr(g, ruta)
        push!(lista, (ruta, g))
    end
    for (ruta, g) in lista
        P = PreparadoBMSSP(g); bmssp!(P, 1); dijkstra(g, 1, DJ_B)
        origenes = rand(Xoshiro(7), 1:nv(g), 5)
        for s in origenes
            for (alg, fn) in (("bmssp", () -> bmssp!(P, s)), ("dijkstra", () -> dijkstra(g, s, DJ_B)))
                ts = Float64[]; local d
                for _ in 1:REPS
                    GC.gc(false); t = @elapsed (d = first(fn())); push!(ts, t)
                end
                @printf(io, "%s,%d,%d,%s,%.0f,%d\n", ruta, nv(g), s, alg, 1e6 * sum(ts) / REPS, checksum(d))
            end
            flush(io)
        end
        println(ruta, " listo")
    end
end
