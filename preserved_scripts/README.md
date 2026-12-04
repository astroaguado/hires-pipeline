# Scripts activos

**Empezar aquí:** [Manual del flujo completo: reducción, interacción, exportación y QA](../documentation/FLUJO_PIPELINE.md).

`base/` enlaza a los módulos mantenidos en HIRES_keck_shared: handle, postprocessing, RV nativa, extracción MAKEE, escalado y tests. Los módulos de trazas y QA también están en `base/`; `quality_assessment/README.md` los identifica sin duplicar accesos. No son copias independientes.

Listar los objetos y setups:

```bash
/home/aguado/miniconda3/bin/python /home/aguado/Desktop/HIRES_definitivo/scripts/workflows/run_object.py --list
```

Repetir handle y postprocessing con la configuración del objeto (ejemplo 9103):

```bash
MPLCONFIGDIR=/tmp/hires_recovery_mpl MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 /home/aguado/miniconda3/bin/python /home/aguado/Desktop/HIRES_definitivo/scripts/workflows/run_object.py 9103
```

Si hay varios setups es obligatorio indicar el nombre del setup como segundo argumento. `--reuse-trace-plots` conserva los mapas existentes y evita regenerarlos cuando no han cambiado los datos ni las trazas. El lanzador escribe en processed/ y no ejecuta el tercer script.

`workflows/run_blue_campaigns.py` conserva el controlador de reducción MAKEE por noche; consulta `--help` antes de usarlo. Sus productos intermedios siguen el almacenamiento técnico de campaigns/targets, mientras que los resultados adoptados están en objects/.

Los scripts históricos están en ../archive/legacy_root; se conservan para trazabilidad y no se recomiendan como punto de entrada después de la reorganización.

`workflows/apply_gaia_names.py` reutiliza la tabla Gaia de la prueba masiva y los catálogos locales. Sin opciones muestra el plan; `--apply` aplica los cambios pendientes. [Correspondencias aplicadas](../documentation/gaia_names/README.md).

Los objetos están agrupados por survey. El lanzador acepta el nombre o alias (`9103`, `ye_36160`) y también la ruta relativa (`DESI/9103`). `--list` muestra survey/objeto. La clasificación no modifica los criterios de reducción.


## Merge adoptado el 14 de octubre de 2026

El postprocessing usa por defecto `frozen_overlap`: conserva la normalización polinómica anterior y combina órdenes en una malla común con pesos de varianza inversa y transición suave de ocho píxeles en sus extremos. Guarda la covarianza introducida por el remuestreo. `merged_overview` se regenera desde los `final_ccd*.fits`, sin suavizado visual adicional. `merged_features` conserva el formato original de 42 ventanas y su normalización local de diagnóstico desde los coadds; no modifica los FITS.

El módulo activo es `base/hires_frozen_merge.py`. `HIRES_POSTPROCESS_METHOD=legacy` permite reproducir la receta antigua y `overlap` conserva el método experimental anterior de ajuste del continuo; ninguno es el valor por defecto.

La comprobación de líneas inyectadas impide sustituir finales si detecta un sesgo de área ≥2%. En ese caso el proceso falla explícitamente y deja candidatos y diagnóstico en `processed/.frozen_overlap_pending/`, manteniendo los finales anteriores. No se debe interpretar el fallo como una reducción terminada.

[Despliegue, excepciones y respaldo de esta actualización](../documentation/overlap_rollout_20261014/README.md).


## Rechazo de exposiciones: opción probada con 43395

`coadd_rejection_mode: "error_aware"`, `coadd_sigma_clip: 5.0` y `coadd_bad_order_fraction: 0.2` habilitan el rechazo que compara cada exposición con las demás y detecta órdenes extensamente corruptos. Se conservan NEXP/NREJECT y `coadd_rejection.json`. El modo anterior sigue siendo el valor por defecto; `coadd_sigma_clip: null` significa que el clipping está desactivado. No se han cambiado las configuraciones del catálogo.

[Experimento y pruebas de 43395](../objects/DESI/43395/setup01_b2x1_C5_e0.073_x0.014/experiments/robust_coadd_20261014/README.md).

### 2026-10-15: excluir órdenes ficticios antes de combinar

`hires_handle_base.mask_placeholder_orders` marca como ausentes los órdenes completos con `Flux == 0` y `Flat == 0`, incluso si contienen errores positivos. Conserva el índice del orden y su solución de longitud de onda; no aplica ningún umbral de flujo a señal real. Evita que el relleno de extracciones antiguas se convierta en cobertura falsa y deforme la normalización. Validado con 53 tests, incluido `test_placeholder_orders.py`.

Experimentos reproducibles de 10350 y 47925: `objects/DESI/<objeto>/experiments/order_support_20261015/`. Script: `scripts/maintenance/order_support_20261015/run.py`. La corrección del lector se aplica a futuras ejecuciones; esta prueba no sobrescribe los combinados previos.


## 2026-10-31: geometría CCD3 y excepción LOA

[Campaña con inversión de columnas útiles de CCD3 antes de MAKEE](../documentation/campaign_20261031_redfix.md). La opción explícita `rv_adopt_loa_all_ccds` adopta el match LOA para todas las exposiciones/CCD de un objeto; exige `rv_loa_override_reason` y un match válido, conserva las CCF medidas y las decisiones anteriores. Está desactivada por defecto. Solo DESI02421 la activa por instrucción del usuario.


## Tercer paso principal: parámetros propios mediante hierro (LTE)

El punto de entrada principal es `base/hires_iron_equilibrium_pipeline.py`: mide y selecciona líneas de Fe I/Fe II, ajusta el equilibrio de excitación e ionización, aplica la relación semiempírica de microturbulencia y refina el análisis con síntesis MKK/SYNPLE. No requiere adoptar Teff/logg de DESI u OSIRIS. Conserva los controles de calidad: sin suficiente Fe o sin convergencia, el resultado queda pendiente; no se sustituye automáticamente por parámetros de catálogo. NLTE se evaluará después.

Se ejecuta tras handle y postprocessing, dentro de `processed/analysis/`, con `analysis_config.json` preparado y validado:

```bash
/home/aguado/miniconda3/bin/python /home/aguado/Desktop/HIRES_definitivo/scripts/base/hires_iron_equilibrium_pipeline.py --experiment /ruta/al/setup/processed/analysis --stage all
```

`base/hires_synple_pipeline.py` queda como alternativa secundaria explícita: adopta parámetros externos y genera síntesis. No es el análisis principal ni se lanza automáticamente si falla el equilibrio. La excepción de DESI83069 con Teff=5260 K y logg=2.5 se mantiene solo en su configuración. La huella principal es LTE, objeto frente a HE1327, con [X/Fe] y [X/H]; Li se informa en tablas, pero no se dibuja en la huella.
