# Ajuste de parámetros para modelo fed-batch de rapamicina

Este proyecto ajusta y audita modelos dinámicos para una fermentación fed-batch de rapamicina. El paquete usa datos experimentales de biomasa (`X`), sustrato/glucosa (`S`) y producto (`P`) para comparar varias estructuras de modelo y guardar el mejor ajuste encontrado.

## Estado actual

- Datos de entrada: `dev_notebooks/rapamycin_data.csv`, con 8 puntos experimentales y separador `;` con coma decimal.
- Mejor estructura guardada: `two_stage_glycerol_feed_uptake_growth_product`.
- Resultado actual del mejor ajuste: score `0.0573661`, RMSE de biomasa `0.396854 g/L`, RMSE de sustrato `1.04647 g/L` y RMSE de producto `44.1617 mg/L`.
- Archivos de salida actuales: `outputs/fit_results.csv`, `outputs/best_parameters.json`, `outputs/best_fit.png` y `outputs/parameter_audit.md`.
- La auditoría de plausibilidad está documentada en español en `outputs/parameter_audit.md`.

## Modelo actual

La estructura ganadora combina:

- crecimiento por consumo de glucosa más aporte de glicerol;
- alimentación de glicerol en dos etapas, con una primera etapa casi nula y una segunda etapa dominante después de `t_feed_switch = 75.2277 h`;
- producción activada por bajo sustrato;
- degradación continua del producto;
- oxígeno disuelto controlado a 30% de saturación.

La simulación mantiene el volumen entre 2000 mL y 3000 mL. La alimentación inferida agrega aproximadamente `99.95 g` de glicerol, predice un máximo residual de `13.78 g/L` y el ajuste fuerza el volumen final experimental de `3000 mL`.

## Interpretación importante

El ajuste reproduce razonablemente `X`, `S` y `P`, pero no debe leerse como una identificación completa de todos los estados latentes.

- El oxígeno disuelto (`O`) no es una predicción independiente: en el mejor modelo se impone como setpoint controlado de 30% de saturación, equivalente a 2.4 mg/L cuando `O_sat = 8 mg/L`.
- El glicerol residual (`G`) no fue medido. Su acumulación aparece porque el modelo infiere una alimentación concentrada más rápida que el consumo celular.
- La alimentación (`F_low`, `F_high`, `t_feed_switch`) está identificada solo de forma indirecta. En el ajuste actual `F_low = 0.00705 mL/h` y `F_high = 17.3462 mL/h`, por lo que debe contrastarse con los registros reales de operación si existen.
- `Ks` fue restringido a `0.1-1.0 g/L`; el nuevo óptimo queda en `0.100056 g/L`, por lo que debe interpretarse como parámetro acotado/no identificable y no como una medición independiente de afinidad.
- Parámetros en borde o cerca del borde, como `Xmax`, `mumaxG`, `K_low` y `kd_X`, indican compensación estructural y no deberían interpretarse como constantes biológicas definitivas.

## Cotas del reajuste actual

El ajuste vigente usa cotas más conservadoras que las versiones exploratorias iniciales:

- `Ks` se restringió a `0.1-1.0 g/L` para evitar una afinidad aparente no fisiológica.
- `Xmax` se acotó a `25 g/L`; el óptimo actual queda cerca de esa cota superior.
- Los parámetros de glicerol se restringieron a rangos operacionales más estrechos, pero siguen siendo efectivos porque no hay mediciones directas de glicerol.
- La activación por bajo sustrato (`K_low`) queda en la cota inferior, lo que sugiere una activación muy abrupta y aún incierta.

## Estructura del repositorio

```text
rapamycin_model/
	data.py        Carga y valida los datos experimentales.
	model.py       Define el sistema dinámico fed-batch y las simulaciones.
	structures.py  Declara las estructuras candidatas y sus cotas.
	fit.py         Ejecuta el ajuste multiarranque y calcula métricas.
	report.py      Exporta resultados y genera la figura del mejor ajuste.
	audit.py       Calcula diagnósticos y escribe la auditoría de parámetros.
run_fit.py       Punto de entrada para ejecutar ajustes desde terminal.
tests/           Pruebas de humo para carga de datos, simulación y ajuste rápido.
outputs/         Resultados generados del ajuste actual.
dev_notebooks/   Datos originales y notebooks de trabajo.
```

## Instalación

El entorno local usado en este proyecto es `.venv`. Si se trabaja con `uv`, sincronice dependencias con:

```powershell
uv sync
```

También puede ejecutar los comandos directamente con el Python del entorno:

```powershell
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

## Uso

Ejecutar un ajuste corto de comprobación:

```powershell
.\.venv\Scripts\python.exe run_fit.py --quick --workers auto
```

Ejecutar el ajuste multiarranque con la configuración por defecto:

```powershell
.\.venv\Scripts\python.exe run_fit.py --workers auto
```

Limitar el ajuste a la estructura actualmente ganadora:

```powershell
.\.venv\Scripts\python.exe run_fit.py --structure two_stage_glycerol_feed_uptake_growth_product --workers 1
```

Regenerar la auditoría de parámetros desde `outputs/best_parameters.json`:

```powershell
.\.venv\Scripts\python.exe -m rapamycin_model.audit
```

## Pruebas

```powershell
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

Las pruebas verifican la carga de datos con coma decimal, la finitud de simulaciones iniciales, el vector de residuales, el setpoint de DO controlado y la evaluación rápida de todas las estructuras candidatas.

## Limitaciones y próximos datos útiles

Para convertir el ajuste en una identificación más robusta se necesitan, idealmente, registros de alimentación real, mediciones de glicerol residual y datos de oxígeno disuelto o al menos el setpoint usado durante el ensayo. Sin esas variables, el modelo actual es útil para reproducir tendencias de `X/S/P` y explorar hipótesis, pero no para validar de forma independiente cinéticas de glicerol, transferencia de oxígeno o degradación de producto.
