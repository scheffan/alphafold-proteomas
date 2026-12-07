@echo off
rem Procesa los .tar nuevos de AlphaFold DB que haya en esta carpeta, guarda las metricas
rem y BORRA cada .tar al terminar. Los organismos que ya tienen metricas_<ORGANISMO>.csv
rem no se vuelven a procesar. El registro queda en run_log_agregar.txt.
cd /d "%~dp0"
py -3 extraer_metricas.py . --borrar-tar > run_log_agregar.txt 2>&1
if errorlevel 1 python extraer_metricas.py . --borrar-tar > run_log_agregar.txt 2>&1
echo FIN codigo=%errorlevel% >> run_log_agregar.txt
