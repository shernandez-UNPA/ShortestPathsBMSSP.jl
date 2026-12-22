# Validación cruzada, lado C++ (Sec. 5.3 del artículo).
# Requiere el driver experiments/experiment.cpp de https://github.com/lcs147/bmssp
# compilado con: g++ -std=c++20 -O3 experiment.cpp -o experiment
# Uso, desde la raíz del repositorio y después de bench/cruzada_julia.jl:
#   BMSSP_EXP=/ruta/al/experiment python3 bench/cruzada_cpp.py
import csv, json, subprocess, os
EXP = os.environ.get('BMSSP_EXP', './experiment')
rows = list(csv.DictReader(open('julia.csv')))
pares = sorted({(r['instancia'], int(r['origen'])) for r in rows}, key=lambda x: (x[0], x[1]))
import os
hechos={(r['instancia'],int(r['origen']),r['alg']) for r in csv.DictReader(open('cpp.csv'))} if os.path.exists('cpp.csv') else set()
with open('cpp.csv', 'a') as out:
    for inst, s in pares:
        ruta = os.path.join('instancias', inst) if inst.startswith('USA') else inst
        for alg in ('bmssp', 'dijkstra'):
            if (inst,s,alg) in hechos: continue
            j = json.loads(subprocess.run([EXP, ruta, alg, '3', str(s - 1)], capture_output=True, text=True, check=True).stdout)
            out.write(f"{inst},{s},{alg},{j['time_us']},{j['checksum']}\n"); out.flush()
        print(inst, s, flush=True)
