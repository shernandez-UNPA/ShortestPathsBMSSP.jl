# Correr con un solo hilo: julia --threads=1,0 --project=. bench/perfil_funciones.jl
using ShortestPathsBMSSP, Profile, Random, Printf
using ShortestPathsBMSSP: PreparadoBMSSP, bmssp!
include(joinpath(@__DIR__, "instancias.jl"))
const MIAS = Set(["_kesimo!","dividir!","insertar!","extraer!","_anteponer!","borrar!","eliminar!","caso_base!","find_pivots!","bmssp_rec!","bmssp!","quitar_elem!","agregar_elem!","quitar_bloque!","nuevo_bloque!","_pos_ub","contiene","dist_u","actualizar!","sanear"])
for (f,k) in [("d3int",20)]
    nom,g=instancia(f,k); P=PreparadoBMSSP(g); bmssp!(P,1)
    Profile.clear(); Profile.init(n=2*10^7, delay=0.001)
    @profile for s in rand(Xoshiro(k),1:nv(g),3); bmssp!(P,s); end
    data=Profile.fetch(include_meta=false); lid=Profile.getdict(data)
    # Para cada muestra: (componente nuestro más profundo, primera función de Base/C por debajo de él)
    cnt=Dict{Tuple{String,String},Int}(); tot=Ref(0); pila=String[]
    function cerrar!()
        isempty(pila) && return
        tot[] += 1
        idx=findfirst(in(MIAS), pila)
        nuestro = idx===nothing ? "(ninguno)" : pila[idx]
        debajo = (idx===nothing || idx==1) ? "(propio)" : pila[idx-1]
        cnt[(nuestro,debajo)] = get(cnt,(nuestro,debajo),0)+1
        empty!(pila)
    end
    for ip in data
        if ip==0; cerrar!(); continue; end
        for fr in get(lid,ip,[]); push!(pila,string(fr.func)); end
    end
    @printf("\n%s 2^%d — top 15 (componente ← función debajo)\n", nom, k)
    for ((a,b),v) in first(sort(collect(cnt),by=x->-x[2]),15)
        @printf("  %5.1f %%  %-14s ← %s\n", 100v/tot[], a, b)
    end
end
