@echo off
REM ============================================================
REM  Fase 4: BM-WC y BM-Opt contra DJ-B, DJ-4, DJ-8 y DJ-R sobre las
REM  cuatro familias. Mismas instancias que las fases 1 y 2.
REM  Duracion estimada: 3 a 4 horas.
REM
REM  Antes de ejecutar:
REM   - Notebook enchufada, plan de energia "Maximo rendimiento".
REM   - Suspension desactivada (Configuracion > Sistema > Energia).
REM   - Todo lo demas cerrado (navegador incluido).
REM
REM  Los CSV quedan en resultados\fase4\ con su registro.txt
REM ============================================================

setlocal EnableDelayedExpansion
cd /d "%~dp0"
if not exist resultados mkdir resultados
if not exist resultados\fase4 mkdir resultados\fase4
set LOG=resultados\fase4\registro.txt

echo Arrancando en 10 segundos. Cerrar esta ventana para cancelar.
timeout /t 10

echo ==== Inicio %date% %time% ==== >> %LOG%

for %%F in (d3int h3int gridR gridED) do (
    echo ---- %%F tramo A 1K-1M vertices inicio !date! !time! >> %LOG%
    start "%%F A" /affinity 4 /high /wait julia --project=. bench\correr_bmssp.jl %%F 10:1:20 20 5 resultados\fase4\%%F_a.csv
    echo ---- %%F tramo A fin !date! !time! >> %LOG%

    echo ---- %%F tramo B 2M-8M vertices inicio !date! !time! >> %LOG%
    start "%%F B" /affinity 4 /high /wait julia --project=. bench\correr_bmssp.jl %%F 21:1:23 10 3 resultados\fase4\%%F_b.csv
    echo ---- %%F tramo B fin !date! !time! >> %LOG%
)

echo ==== Fin !date! !time! ==== >> %LOG%
echo Listo. Resultados en resultados\fase4.
pause
