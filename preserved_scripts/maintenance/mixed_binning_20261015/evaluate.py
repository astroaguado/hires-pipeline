from pathlib import Path
import json,hashlib,shutil
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path('/home/aguado/Desktop/HIRES_definitivo/objects/DESI')
for obj in ['10350','47925']:
 branch=root/obj/'combined_b2x2_current'; p=branch/'processed'
 old=root/obj/'preferred_binned_halpha/processed' if obj=='10350' else Path('/home/aguado/Desktop/desi/keck_2026A/output_hires_47925/halpha_recovery_20261005/outputs')
 fig,axes=plt.subplots(3,1,figsize=(16,10)); rows=[]
 for c,ax in zip(range(1,4),axes):
  new=fits.getdata(p/f'{obj}final_ccd{c}.fits',1);prev=fits.getdata(old/f'{obj}final_ccd{c}.fits',1)
  for tab,label,col in [(prev,'Previous combined product','0.55'),(new,'Current mixed-binning combination','tab:blue')]:
   w=np.asarray(tab['WAVE']);f=np.asarray(tab['FLUX']);g=np.isfinite(w)&np.isfinite(f)
   ax.plot(w[g],f[g],lw=.35,color=col,label=label)
  ax.set_ylim(.1,1.45);ax.set_title(f'{obj} — CCD{c}');ax.set_xlabel('Rest air wavelength (Å)');ax.set_ylabel('Normalized flux');ax.legend(fontsize=8)
  good=np.isfinite(new['FLUX'])&np.isfinite(new['ERR'])&(new['ERR']>0)
  rows.append(dict(ccd=c,valid_wave_min_A=float(new['WAVE'][good].min()),valid_wave_max_A=float(new['WAVE'][good].max()),valid_pixels=int(good.sum()),overlap_pixels=int((good&(new['NORDER']>1)).sum()),max_contributing_exposures=int(np.nanmax(fits.getdata(p/f'{obj}coadd_ccd{c}.fits','NEXP')))))
 fig.tight_layout();fig.savefig(branch/'comparison_previous.png',dpi=160);plt.close(fig)
 prov=json.loads((p/'postprocess_provenance.json').read_text())
 bias=max(x['max_line_area_bias'] for x in prov['products'])
 manifest=json.loads((branch/'input_manifest.json').read_text())
 for row in manifest:
  for v in row['sources'].values():assert hashlib.sha256(Path(v['path']).read_bytes()).hexdigest()==v['sha256']
 excluded=[x.strip() for x in (p/f'{obj}_rv_strategy.txt').read_text().splitlines() if 'applied=missing' in x]
 report=dict(object=obj,reference=str(old),ccds=rows,max_line_transfer_bias=bias,excluded_rv_measurements=excluded,source_hashes_unchanged=True,software_rebinned_arms=sum(x['factor']==2 for x in manifest),already_2x2_arms=sum(x['factor']==1 for x in manifest))
 (branch/'validation.json').write_text(json.dumps(report,indent=2))
 shutil.copy2(f'/tmp/mixed_{obj}.log',branch/'run.log')
 text=f'''# {obj}: combinación de binning con la pipeline actual

Handle y postprocessing completados para {len(manifest)//3} exposiciones únicas. Productos en [processed](processed/); [comparación con el combinado anterior](comparison_previous.png).

Se parte de las extracciones actuales de los dos setups. Sólo los brazos de 4056/4096 píxeles se promedian por parejas; los de 2028/2048 ya rebineados se conservan. Error propagado en cuadratura, sin convertir errores negativos en medidas válidas. La solución de longitud de onda se transforma analíticamente al centro de cada pareja. Se conservan las marcas EDGEORD de extracción experimental. No se repite MAKEE ni se ejecuta el tercer script.

CCF en píxel, después RV por CCD con dos templates y los fallbacks documentados en processed/{obj}_rv_strategy.txt. Coadd con rechazo de 5 sigma considerando errores, rechazo de regiones de órdenes discrepantes con soporte de otras exposiciones y unión de cobertura. Postprocessing frozen_overlap con ponderación por varianza y transición de pesos en los solapes. Se conserva el diseño original de merged_features.

La referencia histórica es `{old}`. Para 10350 corresponde al combinado preferido con recuperación de Hα; para 47925, a la recuperación de Hα basada en alloldbluefix_relaxed040. Las recetas antiguas recortaban órdenes; aquí se usan los individuales actuales completos y el rechazo estadístico, sin copiar ciegamente esos recortes.

Máxima desviación de área en las pruebas de transferencia del merge: {100*bias:.3f} %. Es una prueba numérica del merge, no una validación de la normalización o de todas las extracciones. Hα está en CCD2; CCD3 no tiene cobertura de esa línea y necesita el fallback documentado.

'''
 text+='| CCD | Cobertura válida mínima–máxima (Å), con huecos | Máximo de exposiciones |\n|---|---|---|\n'
 for r in rows:text+=f"| {r['ccd']} | {r['valid_wave_min_A']:.1f}–{r['valid_wave_max_A']:.1f} | {r['max_contributing_exposures']} |\n"
 text+='\nEl azul extremo sigue siendo ruidoso y parte de él procede de extracción experimental. Persisten distorsiones del continuo en bordes y bandas telúricas; no se afirma una mejora global de SNR ni de normalización. La comparación visual no iguala la resolución instrumental y no permite medir una ganancia de SNR. El binning por software no reproduce la ventaja de ruido de lectura del binning físico.\n'
 if excluded:text+='\nEn 47925, HI.20260522.34793.91 queda fuera de CCD1 y CCD3 por RV no fiable; sí contribuye a CCD2. No se ha inventado una RV para forzar su inclusión.\n'
 text+='\nLas ramas separadas y el combinado preferido anterior permanecen intactos. Esta rama nueva está disponible para revisión y no cambia automáticamente adopted_product.json. input_manifest.json conserva los archivos fuente y sus hashes, comprobados al finalizar; config.json y run.py permiten reproducir el proceso.\n'
 (branch/'README.md').write_text(text)
 readme=root/obj/'README.md';s=readme.read_text();link='\n\n## Combinación actual de los dos binning (15 octubre 2026)\n\n[combined_b2x2_current](combined_b2x2_current/README.md): handle y postprocessing actuales, nuevas extracciones y solapes ponderados. Incluye comparación y limitaciones; se conservan las ramas anteriores.\n'
 if '## Combinación actual de los dos binning' not in s:readme.write_text(s+link)
 print(json.dumps(report))
