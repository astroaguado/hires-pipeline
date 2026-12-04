# Recuperación HIRES — estado final de esta fase (2026-10-06)

Se verificaron 148 FITS finales pertenecientes a 53 conjuntos de trabajo. Los
53 conservan al menos 21 píxeles válidos entre 6561 y 6565 Å. Son conjuntos o
experimentos, no 53 estrellas distintas ni 53 recuperaciones independientes.
`final_product_validation.csv` contiene las rutas y coberturas; `validation_summary.json`
y `postprocess_refresh_results.json` registran los resultados. Los 53 trabajos
de actualización del postprocessing terminaron sin error.

## Resultados

- Experimentos de Hα sobre extracciones existentes: carpetas hermanas
  `halpha_recovery_20261005`, enumeradas en `existing_cases.json`.
- Mayo de 2025 y noviembre de 2025: `targets/`, 11 conjuntos, handle/post completos.
  Los cuatro conjuntos de mayo incorporan extracción azul extendida hasta
  aproximadamente 3500 Å. En 2505 y 77600 se conservó además un orden Hα de una
  extracción individual anterior de la misma exposición, con procedencia en
  `halpha_order_restoration.json`; no se duplicó la exposición.
- Noviembre de 2025: las 19 exposiciones llevan el filtro científico GG475.
  Se redujeron verde/rojo; no se interpreta el intento azul como cobertura UV.
- Enero/marzo de 2026: `halpha_raw_only/targets/` contiene las cuatro recuperaciones
  adicionales de ye_06400, ye_37760, 54243 y ye_56704.
- ye_36160: la exposición HI.20260723.38107.99 se reextrajo con masters de su
  propia noche. Azul: 28 órdenes MAKEE y dos de apertura directa; verde nuevo;
  rojo individual anterior conservado. Se combinó con las tres de octubre en
  `../keck_2026B_bis/targets/ye_36160/full_july_recovery_20261005/outputs`.
  Entre 3550–3570 Å, la mediana Flux/Err pasa de 9,38 a 11,01; en 3600–3620 Å,
  de 10,62 a 12,05. En 3505–3530 Å no mejora (0,59 a 0,49).
  Ver `ye36160_blue_comparison.png` y su JSON. Es Flux/Err propagado, no una
  estimación independiente del ruido mediante dispersión entre exposiciones.
- J0815 2018/2023: resultados nuevos, masters y comparación en
  `../../HIRES_definitivo/README.md`. Las trece exposiciones se redujeron,
  combinaron por noche y procesaron. Hα en ambas noches; la de 2023 utiliza
  apertura parcial experimental del borde rojo.

## Cambios incorporados al código compartido

`../../HIRES_keck_shared/RECOVERY_AND_RV_MODES.md` describe:

- selección de `pixel_ccf`, `no_pixel_ccf` o `rv_native_first`;
- referencias por brazo y conservación de la unión de órdenes;
- conservación de Hα parcial en handle y postprocessing;
- corrección del rechazo cuando MAD=0;
- máscaras experimentales en coadds y finales;
- procedencia de configuración/código;
- herramientas comunes de apertura directa, staging, calibración de arcos y
  transformación de coordenadas según MK_CLIP/DATASEC;
- binarios MAKEE modificados y script de compilación reproducible.

Diez pruebas de regresión pasan (`shared_tests.log`); los tres modos RV también
pasaron pruebas completas sobre el mismo caso 9103 (`validation_modes/`). La
compilación de las dos variantes MAKEE se verificó sin sustituir sus binarios
activos. No se ejecutó el tercer paso de análisis estelar.

## Qué sigue requiriendo trabajo o datos

- Los paquetes de 2024-11-02 están archivados en HIRES_definitivo y preparados
  para la siguiente fase de nueva reducción; esta fase procesa 2018 y 2023.
- No se localizaron todavía masters/calibraciones adecuados para homogeneizar
  la extracción de 2025-12-31 y el setup azul de 2026-01-13. Este último setup
  no incluye Hα: requiere otra configuración/visita para esa línea.
- Recuperar Hα en un combinado no significa que todas sus exposiciones cubran
  Hα. En 9103 la contribución comprobada sigue siendo la noche del 2 de mayo;
  la recuperación individual del 3 de mayo no está demostrada.
- Los extremos forzados tienen ruido, posibles pérdidas de apertura y
  extrapolación en longitud de onda. Las cuentas se guardan para inspección;
  no se declaran aptas automáticamente para abundancias o velocidades precisas.
- Revisar especialmente las decisiones tradicionales de RV de 2505: las dos
  plantillas no coinciden y hay decisiones heredadas del ancla. No se presenta
  esa RV como validada por este trabajo de recuperación de cobertura.
- J0815 2018 gana cobertura, pero la reducción antigua conserva mayor Flux/Err
  en parte del intervalo común. El siguiente ensayo debe aislar fondo,
  centrado y perfil de extracción con idénticos datos, antes de declarar
  que la receta nueva supera globalmente a la anterior.

El experimento preferido con binning de 10350 permanece sin modificar; su
recuperación se guarda en una carpeta hermana. Venus quedó excluido.
