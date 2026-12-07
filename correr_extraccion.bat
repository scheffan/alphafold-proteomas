@echo off
cd /d "%~dp0"
py -3 extraer_metricas.py > run_log.txt 2>&1
if errorlevel 1 python extraer_metricas.py > run_log.txt 2>&1
echo FIN codigo=%errorlevel% >> run_log.txt
