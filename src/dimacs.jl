# Lector del formato .gr del 9th DIMACS Implementation Challenge.
#
#   c comentario
#   p sp <n> <m>
#   a <u> <v> <peso>
#
# Las redes viales USA-road-t.* y USA-road-d.* vienen en este formato.

"""
    leer_dimacs(ruta) -> GrafoCSR{Int32}

Lee un archivo .gr (también acepta .gr.gz si está descomprimido antes).
"""
function leer_dimacs(ruta::AbstractString)
    n = 0
    m = 0
    orig = Int32[]
    dest = Int32[]
    pesos = Int32[]
    open(ruta, "r") do io
        for linea in eachline(io)
            isempty(linea) && continue
            c = linea[1]
            if c == 'a'
                campos = split(linea)
                push!(orig, parse(Int32, campos[2]))
                push!(dest, parse(Int32, campos[3]))
                push!(pesos, parse(Int32, campos[4]))
            elseif c == 'p'
                campos = split(linea)
                n = parse(Int, campos[3])
                m = parse(Int, campos[4])
                sizehint!(orig, m)
                sizehint!(dest, m)
                sizehint!(pesos, m)
            end
        end
    end
    n > 0 || throw(ArgumentError("no se encontró la línea 'p sp n m' en $ruta"))
    length(orig) == m || @warn "El encabezado declara $m arcos pero se leyeron $(length(orig))"
    return GrafoCSR(n, orig, dest, pesos)
end
