# Manual de flujo HIRES: desde los datos hasta la revisión final

Actualizado: 17 de octubre de 2026. Describe el código actual, separando producción de pruebas. El editor está habilitado para DESI 83069 y 9103.

## 1. Qué recorrido existe hoy

```text
Datos científicos + calibraciones, separados por noche/setup
    ↓ MAKEE: calibración, trazado, extracción y solución de longitud de onda
Extracciones individuales + masters + información de recuperación de órdenes
    ↓ handle: alineación opcional al píxel, RV por CCD, escalado y combinación
processed/*coadd_ccdN.fits + informes de RV + controles de extracción/combinación
    ↓ postprocessing automático: continuo, normalización y merge de solapes
processed/*final_ccdN.fits + diagnósticos + figuras de producción
    │
    └─ Abrir editor experimental, que parte del COADD, no del final normalizado
         ↓ revisar RV → exposiciones → continuo/recortes → solapes
         ↓ aceptar todos los órdenes del CCD
         experiments/interactive_continuum_poc/export_*/...final...fits
         + sesión, modelos, procedencia y comprobaciones numéricas
```

**El lanzador automático no se detiene para abrir el editor.** Actualmente completa handle y postprocessing. La intervención empieza después, abriendo un experimento sobre sus coadds. Por tanto, el final automático sirve de comparación, no significa que la revisión manual haya terminado.

**La revisión por exposición es otra rama experimental:** normaliza cada exposición antes de combinar, hereda recetas y exporta un orden. Todavía no alimenta automáticamente el exportador de CCD completo ni sustituye el flujo de producción.

## 2. Empezar con datos nuevos o continuar una reducción

1. Identificar objeto por coordenadas y alias; agrupar por objeto, pero separar setups incompatibles. No unirlos porque compartan nombre. Los tratamientos especiales de 10350/47925 requieren su receta propia.
2. Comprobar las exposiciones científicas, las calibraciones aplicables y los masters disponibles para cada noche/setup. No confundir la falta de cobertura instrumental con una extracción fallida.
3. Reducir con MAKEE usando la receta de recuperación correspondiente. Conservar masters, trazas, solución de longitud de onda y procedencia de órdenes recuperados/extrapolados. Una extracción presente no garantiza una calibración fiable.
4. Revisar los mapas de trazas de las tres CCD y los registros de extracción. Los controles posteriores no reparan automáticamente una extracción incorrecta.
5. Preparar/verificar el `config.json` del setup: entradas, exposiciones autorizadas, calibraciones, alineación al píxel, ventanas RV y combinación.

El controlador de campañas es `scripts/workflows/run_blue_campaigns.py`; su configuración depende de la noche. Consultar su ayuda y la receta de campaña antes de ejecutar. El lanzador de objetos siguiente **no ejecuta MAKEE**.

## 3. Ejecutar handle y postprocessing

Listar objetos/setups:

```bash
/home/aguado/miniconda3/bin/python /home/aguado/Desktop/HIRES_definitivo/scripts/workflows/run_object.py --list
```

Ejemplo para un objeto con un solo setup:

```bash
MPLCONFIGDIR=/tmp/hires_recovery_mpl MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 \
/home/aguado/miniconda3/bin/python /home/aguado/Desktop/HIRES_definitivo/scripts/workflows/run_object.py 9103
```

Si hay varios setups, añadir su nombre exacto como segundo argumento. Este comando escribe en `processed/`: no es una previsualización. `--reuse-trace-plots` evita regenerar mapas solo cuando datos y trazas siguen siendo los mismos. No ejecuta el tercer script de análisis sintético.

Handle distingue la alineación al píxel del cálculo de RV por CCF con templates. Revisar la RV aplicada a cada exposición/CCD y cualquier donación o excepción en `*_rv_strategy.txt` y los detalles JSON. No asumir una única RV para las tres CCD. El clipping depende del `config.json`; no debe darse por activado sin comprobarlo.

El postprocessing adoptado usa `frozen_overlap`: normalización de base y combinación con varianza inversa, transición en bordes y covarianza de remuestreo. No es una copia completa de la pipeline de ESO. Su prueba de transferencia de líneas bloquea la sustitución de finales si el sesgo alcanza el umbral del 2%; un fallo deja candidatos en `.frozen_overlap_pending/`. Un final antiguo que siga presente no demuestra que la ejecución nueva haya acabado bien.

## 4. Cuándo y cómo entrar en la parte interactiva

Arrancar el editor:

```bash
/home/aguado/Desktop/HIRES_definitivo/scripts/interactive_continuum/start.sh
```

Abrir http://127.0.0.1:8765 y seleccionar objeto, CCD y orden. Si ya está arrancado, basta con abrir la dirección. Tras una actualización de interfaz, recargar la página.

Entrada: `processed/*coadd_ccdN.fits`, con el recorte inicial de 100 píxeles por borde que aplica el editor. No se recuperan esos píxeles mediante los controles de recorte. Las exposiciones individuales se reconstruyen cuando se solicitan sus paneles. Las sesiones residen en `<setup>/experiments/interactive_continuum_poc/session_ccdN.json` y pueden retomarse si las fuentes no han cambiado.

Orden recomendado de revisión:

1. **RV, antes del continuo.** Revisar ventana de CCF, ambos templates, picos y RV por CCD. Calcular una prueba no la adopta. Adoptar una RV es explícito y obliga a revisar nuevamente los continuos de ese CCD porque cambia la recombinación.
2. **Calidad de exposiciones.** Crear el mapa exposición × orden, inspeccionar discrepancias y, si hace falta, consultar la traza 2D. Marcar intervalos corruptos o excluir una exposición/orden con motivo. Las banderas automáticas son avisos, no aprobación científica.
3. **Combinación.** Inspeccionar pesos y rechazos. Para que la recombinación propuesta alimente el ajuste/exportación del editor principal, activar `Use recombination for this order`. Un simple gráfico de exposiciones no la activa.
4. **Continuo por orden combinado.** Elegir modelo, grado/flexibilidad, rechazos, iteraciones y ventanas. Una exclusión del ajuste conserva la señal científica; un `Science cut` elimina su contribución al merge. Revisar líneas anchas, extremos y extrapolaciones.
5. **Solapes.** Actualizar `Refresh CCD & overlaps`. Comparar vecinos, discrepancias, errores, pesos y cobertura. Si se usa el ajuste acoplado, seleccionar ventanas realmente de continuo y revisar ambos órdenes tras aplicarlo.
6. **Aceptar.** `Save draft` permite retomar trabajo; `Accept & next` registra la revisión. Revisar también las exclusiones. La marca QA `checked` no equivale a aceptar el continuo.

Conviene capturar recetas A/B para comparar decisiones. Cambiar RV, escalado, máscaras o continuo después de revisar requiere actualizar las vistas y revisar de nuevo los productos afectados. No interpretar una vista antigua como el estado actual.

## 5. Alternativa: normalizar exposición por exposición y heredar la receta

Panel `Per-exposure continuum — inherited recipes`:

1. Seleccionar el orden y pulsar `Load this order`.
2. Elegir referencia; por defecto es la primera exposición disponible ordenada por nombre, no necesariamente la de mayor SNR.
3. Ajustar y aceptar su continuo. Se pueden dibujar ventanas, exclusiones y cortes con el ratón o introducir intervalos en Å.
4. `Accept & next exposure` ofrece a la siguiente exposición la receta de referencia, recalculando el continuo con sus propios datos. No copia alturas de anclaje, RV, máscaras de cósmicos ni exclusiones de exposiciones.
5. Revisar/aceptar o modificar cada propuesta. Una exposición ya aceptada conserva su receta; `Use reference recipe again` propone reemplazarla explícitamente. Un orden sin cobertura suficiente no se empareja por su número.
6. Con todas las exposiciones disponibles revisadas, `Preview accepted coadd` muestra su combinación normalizada; `Export this experimental order` guarda un FITS independiente y su procedencia.

**Límite actual:** esta rama exporta un orden, no un CCD completo. Su aceptación no acepta los órdenes del editor principal, ni su coadd pasa automáticamente al merge de ese editor. Sirve para evaluar normalizar antes de combinar frente a normalizar el combinado. No mezclar archivos de ambas ramas como si fueran una única reducción aprobada.

## 6. Cuándo se termina la revisión y qué se exporta

Para el editor principal, terminar un CCD significa:

- Todos sus órdenes están aceptados; los descartados están explícitamente excluidos y revisados.
- No quedan ajustes inválidos en órdenes incluidos.
- Se ha actualizado el merge y revisado la cobertura, los solapes y las líneas importantes.
- Se ha pulsado `Generate experimental CCD FITS` y comprobado su resultado.

Repetir para cada CCD disponible. El exportador no marca el objeto entero como científicamente aprobado.

Cada exportación crea un directorio `export_*` independiente con un FITS `TESTONLY=True`, los órdenes normalizados, el continuo, el merge, información de errores/covarianza y cortes. Incluye `session.json`, `continuum_models.json`, `exposure_provenance.json`, `software_provenance.json` y `merge_validation.json`; si hubo cambios de RV añade su estrategia/metadatos. `PASS_TRANSFER` comprueba transferencia numérica de líneas; **no certifica que el continuo sea correcto**. `FAIL_TRANSFER` impide considerar el resultado válido para adopción. Los errores aún no incluyen incertidumbre del ajuste de continuo ni toda la covarianza de extracción.

La exportación no sobrescribe los finales de producción ni ejecuta el tercer script.

## 7. En qué momento aparecen los plots de control

| Control | Momento / origen | Qué permite comprobar |
|---|---|---|
| Mapas de trazas de CCD1/2/3 | Handle, si están habilitados; `processed/detector_traces/` | Correspondencia de extracción y detector |
| Informes/diagnósticos RV | Handle; además pruebas explícitas en el editor | Templates, ventanas, decisiones y RV aplicadas |
| `*_diagnostic.pdf` | Postprocessing automático | Continuo y normalización por orden de esa ejecución |
| `*_merged_overview.png` | Postprocessing adoptado, a partir de sus `final_ccd*.fits` | Aspecto global del producto final automático |
| `*_merged_features.png` | Diagnóstico de 42 ventanas desde los coadds, con normalización local | Líneas seleccionadas; no representa exactamente la normalización del final |
| Mapa QA, exposiciones, continuo, solapes, sensibilidad, detector | Paneles interactivos al calcular/actualizar | Decisiones de la sesión experimental actual |
| `merge_validation.json` | Exportación interactiva de CCD | Transferencia numérica del merge experimental |

**Pendiente de integrar:** el exportador interactivo todavía no genera automáticamente un paquete PDF/PNG equivalente a los plots de producción para su propio FITS. Los gráficos del navegador son vistas de revisión; no son un informe persistente completo. Los plots que permanecen en `processed/` pertenecen al flujo automático, no a una exportación manual posterior.

No relanzar sin más el postprocessing estándar sobre los coadds para “sacar los plots manuales”: recalcularía el continuo automático. El cierre futuro debe renderizar los diagnósticos directamente desde el FITS y la sesión exportados, conservando exactamente los ajustes revisados. Hasta que exista esa conexión, distinguir «exportación experimental terminada» de «paquete final con QA publicado».

## 8. Qué falta para un flujo único de principio a fin

1. Conectar opcionalmente las recetas por exposición al ensamblado de todos los órdenes/CCD, con revisión y procedencia completas.
2. Generar el paquete de plots desde cada exportación interactiva, sin renormalizarla.
3. Definir una adopción explícita y reproducible del experimento aprobado hacia producción, con respaldo y coherencia entre FITS/plots/informes.
4. Solo después, habilitar el editor para el resto de objetos y automatizar una pausa/reanudación en el punto de revisión.

Estas conexiones no están implementadas por el hecho de que los controles individuales funcionen. Por ahora el flujo automático sigue operativo y el interactivo permanece como prueba independiente.

## Referencias locales

- [Lanzadores y método de producción](../scripts/README.md)
- [Manual técnico de los controles interactivos](../scripts/interactive_continuum/README.md)
- [Lanzador handle + postprocessing](../scripts/workflows/run_object.py)
- [Código del exportador interactivo](../scripts/interactive_continuum/app.py)
- [Normalización individual experimental](../scripts/interactive_continuum/exposure_continuum.py)


## Actualización 2026-10-31: CCD3 con cable cruzado

Antes de MAKEE, esta campaña requiere restaurar la orientación de las columnas útiles de CCD3 en ciencia y calibraciones. No invertir los espectros 1D después de extraer ni invertir el overscan. La corrección es explícita para los datos afectados, no para todas las fechas. Véase [reducción de la noche y excepciones de procesado](campaign_20261031_redfix.md). J0815 conserva tres setups separados; 2MASSJ0515-1754 termina tras MAKEE, sin handle ni postprocessing.


## Tercer paso principal: parámetros propios mediante hierro (LTE)

El punto de entrada principal es `base/hires_iron_equilibrium_pipeline.py`: mide y selecciona líneas de Fe I/Fe II, ajusta el equilibrio de excitación e ionización, aplica la relación semiempírica de microturbulencia y refina el análisis con síntesis MKK/SYNPLE. No requiere adoptar Teff/logg de DESI u OSIRIS. Conserva los controles de calidad: sin suficiente Fe o sin convergencia, el resultado queda pendiente; no se sustituye automáticamente por parámetros de catálogo. NLTE se evaluará después.

Se ejecuta tras handle y postprocessing, dentro de `processed/analysis/`, con `analysis_config.json` preparado y validado:

```bash
/home/aguado/miniconda3/bin/python /home/aguado/Desktop/HIRES_definitivo/scripts/base/hires_iron_equilibrium_pipeline.py --experiment /ruta/al/setup/processed/analysis --stage all
```

`base/hires_synple_pipeline.py` queda como alternativa secundaria explícita: adopta parámetros externos y genera síntesis. No es el análisis principal ni se lanza automáticamente si falla el equilibrio. La excepción de DESI83069 con Teff=5260 K y logg=2.5 se mantiene solo en su configuración. La huella principal es LTE, objeto frente a HE1327, con [X/Fe] y [X/H]; Li se informa en tablas, pero no se dibuja en la huella.
