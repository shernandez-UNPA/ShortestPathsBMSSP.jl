# Correr con un solo hilo: julia --threads=1,0 --project=. bench/perfil_componentes.jl
using ShortestPathsBMSSP, Profile, Random, Printf
using ShortestPathsBMSSP: PreparadoBMSSP, bmssp!
include(joinpath(@__DIR__, "instancias.jl"))
# Categorías: se asigna cada muestra al componente más profundo de esta lista que aparezca en la pila.
const CATS = ["_kesimo!", "dividir!", "insertar!", "extraer!", "_anteponer!", "borrar!", "eliminar!",
              "caso_base!", "find_pivots!", "bmssp_rec!", "bmssp!"]
function perfilar(f, k; reps=4)
    nom, g = instancia(f, k); P = PreparadoBMSSP(g); bmssp!(P, 1)
    ss = rand(Xoshiro(k), 1:nv(g), reps)
    Profile.clear(); Profile.init(n=10^8, delay=0.0005)
    @profile for s in ss; bmssp!(P, s); end
    data = Profile.fetch(include_meta=false); lidict = Profile.getdict(data)
    cuenta = Dict{String,Int}(); gc = 0; total = 0
    # Recorrer muestras: separadas por 0 en data (Julia ≥1.8: bloques terminan con metadatos y dos ceros)
    pila = String[]
    i = 1
    function asignar!(pila)
        isempty(pila) && return
        total += 1
        cat = "otros"
        for nombre in pila                     # pila: del frame más profundo al más externo
            j = findfirst(==(nombre), CATS)
            if j !== nothing; cat = CATS[j]; break; end
            if occursin("gc", lowercase(nombre)) && (occursin("jl_gc", nombre) || occursin("gc_collect", nombre)); cat = "GC"; break; end
        end
        cuenta[cat] = get(cuenta, cat, 0) + 1
    end
    while i <= length(data)
        ip = data[i]
        if ip == 0
            # fin de bloque: en el formato nuevo hay metadatos antes; Profile ya los dejó al final del bloque
            asignar!(pila); empty!(pila)
            # saltar ceros consecutivos
            while i <= length(data) && data[i] == 0; i += 1; end
            continue
        end
        for fr in get(lidict, ip, [])
            push!(pila, string(fr.func))
        end
        i += 1
    end
    @printf("\n%s 2^%d  (%d muestras)\n", nom, k, total)
    for (c, v) in sort(collect(cuenta), by = x -> -x[2])
        @printf("  %-14s %5.1f %%\n", c, 100v / total)
    end
end
for (f, k) in [("d3int", 20), ("gridR", 20), ("d3int", 22), ("gridR", 22)]
    perfilar(f, k)
end
