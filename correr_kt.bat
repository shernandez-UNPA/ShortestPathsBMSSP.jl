@echo off
REM ============================================================
REM  BM-kt: BM-Opt (parametros de Duan et al.) contra BM-Tuned y los Dijkstra,
REM  cuatro familias de 2^16 a 2^23 vertices y redes viales.
REM  Duracion estimada: 2 a 3 horas.
REM
REM  Antes de ejecutar:
REM   - Notebook enchufada, plan de energia "Maximo rendimiento".
REM   - Suspension desactivada (Configuracion > Sistema > Energia).
REM   - Todo lo demas cerrado (navegador incluido).
REM
REM  Los CSV quedan en resultados\kt\ con su registro.txt
REM ============================================================

setlocal EnableDelayedExpansion
cd /d "%~dp0"
if not exist resultados mkdir resultados
if not exist resultados\kt mkdir resultados\kt
set LOG=resultados\kt\registro.txt

echo Arrancando en 10 segundos. Cerrar esta ventana para cancelar.
timeout /t 10

echo ==== Inicio %date% %time% ==== >> %LOG%

for %%F in (d3int h3int gridR gridED) do (
    echo ---- %%F tramo A 64K-1M vertices inicio !date! !time! >> %LOG%
    start "%%F A" /affinity 4 /high /wait julia --project=. bench\correr_kt.jl %%F 16:1:20 20 5 resultados\kt\%%F_a.csv
    echo ---- %%F tramo A fin !date! !time! >> %LOG%

    echo ---- %%F tramo B 2M-8M vertices inicio !date! !time! >> %LOG%
    start "%%F B" /affinity 4 /high /wait julia --project=. bench\correr_kt.jl %%F 21:1:23 10 3 resultados\kt\%%F_b.csv
    echo ---- %%F tramo B fin !date! !time! >> %LOG%
)

for %%R in (NY BAY COL) do (
    start "%%R kt" /affinity 4 /high /wait julia --project=. bench\correr_kt.jl instancias\USA-road-t.%%R.gr 0 20 5 resultados\kt\%%R_kt.csv
)

echo ==== Fin !date! !time! ==== >> %LOG%
echo Listo. Resultados en resultados\kt.
pause
