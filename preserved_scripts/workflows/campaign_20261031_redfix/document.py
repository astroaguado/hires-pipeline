from pathlib import Path
import json,csv,shutil,collections,hashlib
R=Path('/home/aguado/Desktop/HIRES_definitivo');P=R/'.support/campaigns_20261031_redfix';cases=[Path(x) for x in json.loads((P/'cases.json').read_text())];only=[Path(x) for x in json.loads((P/'reduction_only.json').read_text())]
for case in cases+only:
 raw=json.loads((case/'reduction/raw_sources.json').read_text())
 with (case/'reduction/source_locations.csv').open('w') as f:
  wr=csv.DictWriter(f,fieldnames=['exposure','night','target','original_raw','oriented_raw']);wr.writeheader();wr.writerows(dict(exposure=r['id'],night=r['night'],target=r['target'],original_raw=r['original_file'],oriented_raw=r['file']) for r in raw)
 root=case.parent;setups=sorted(p for p in root.glob('setup*') if p.is_dir());(root/'README.md').write_text('# '+root.name+'\n\n'+('Reduction only; no handle, postprocessing or synthesis, per user instruction.\n\n' if case in only else '')+'| Setup | Reduction | Products |\n|---|---|---|\n'+''.join(f'| {p.name} | [reduction]({p.name}/reduction/) | '+(f'[processed]({p.name}/processed/)' if p not in only else 'Reduction only')+' |\n' for p in setups)+'\nDifferent setups are not combined. The 2026-10-31 data have CCD3 crossover orientation corrected before MAKEE.\n')
for p in only:(p/'reduction_complete.json').write_text(json.dumps(dict(status='reduced_only',pipeline_intentionally_not_run=True,files=[str(x.relative_to(p)) for x in (p/'reduction/pipeline_inputs').rglob('*Flux.fits')]),indent=2))
for src in (P/'masters').iterdir():
 dest=R/'calibrations/masters/red_orientation_20261031'/src.name
 if not dest.exists():shutil.copytree(src,dest)
for group in ['DESI','DESIRES','Gaia_XP']:
 root=R/'objects'/group;(root/'README.md').write_text('# '+group+'\n\n'+''.join(f'- [{p.name}]({p.name}/README.md)\n' for p in sorted(root.iterdir()) if p.is_dir() and (p/'identity.json').exists()))
f=R/'documentation/surveys/classification.json';rows=json.loads(f.read_text());names={x['name'] for x in rows}
for case in cases+only:
 root=case.parent;d=json.loads((root/'identity.json').read_text())
 if d['name'] not in names:rows.append(dict(name=d['name'],survey=d['survey'],reason=d['survey_classification_reason'],old_path=str(root),path=str(root),relative_directory=str(root.relative_to(R/'objects'))));names.add(d['name'])
f.write_text(json.dumps(rows,indent=2)+'\n')
with f.with_suffix('.csv').open('w') as out:
 wr=csv.DictWriter(out,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
(R/'documentation/surveys/object_list.txt').write_text('\n'.join(x['relative_directory'] for x in rows)+'\n')
(R/'documentation/campaign_20261031_redfix.md').write_text('''# Noche 2026-10-31: reducción corregida por inversión de CCD3

Esta versión sustituye a la primera reducción de la noche. El aviso del observatorio confirma que el cable cruzado invierte el eje físico x de CCD3. En estos FITS corresponde a las columnas útiles de DATASEC, no a invertir el vector de longitudes de onda ya extraído.

Se invirtieron las columnas activas de CCD3 en copias de ciencia, referencia de traza y masters de bias/flat/arco. Prescan, overscan y CCD1/CCD2 permanecen intactos. Los originales se conservan. La mediana y esta permutación conmutan: los masters combinados originales se transformaron sin mezclar setups. Cada copia conserva RDXFLIP, checksums y un fichero de procedencia con hash del original. Prueba de regresión: `hires_makee_recovery/test_red_orientation.py`.

MAKEE vuelve a calibrar automáticamente el rojo del setup DESI (10 órdenes). El setup DESIRES requiere reidentificar el arco ya corregido contra la biblioteca y ajustar los centroides del arco nuevo; recupera 9 órdenes. Los residuos y las comprobaciones con líneas reservadas se guardan junto a las extracciones. La calibración satisfactoria anterior no corregía la geometría ni recuperaba el orden perdido.

## Alcance

- 16 exposiciones, 8 objetos; todos reducidos en las tres CCD.
- DESI02421: 5 exposiciones; CCF azul en Ca H/K, 3925–3975 Å; CCF al píxel habilitada. Conserva el tratamiento por CCD y las donaciones documentadas cuando faltan ventanas.
- DESIRES43396: 2; DESIRES18121, DESIRES73776 y DESIRES75675: 1 cada uno.
- J0815+4729: 3 exposiciones nuevas en setup03 (2026); setup01 (2018) y setup02 (2023) permanecen separados y sin modificar.
- ye_10464: 2 exposiciones; coincide a 0.204 arcsec con Gaia 661469566820910464 del catálogo golden local. Nombre canónico ye_661469566820910464, en Gaia_XP.
- 2MASSJ0515-1754: 1 exposición, **solo reducción**. No se ejecuta handle, postprocessing ni síntesis.

## Ubicación y estado

Productos vigentes: `objects/<survey>/<objeto>/<setup>/processed/`; J0815 y 2MASS están directamente en objects/. Productos anteriores de esta noche: `archive/pre_red_orientation_20261031/` dentro de cada setup afectado, marcados SUPERSEDED. No deben mezclarse con los actuales.

Masters corregidos visibles: `calibrations/masters/red_orientation_20261031/`. Inventario, transformaciones, extracciones, arcos, validación y logs: `.support/campaigns_20261031_redfix/`. Scripts reproducibles: `scripts/workflows/campaign_20261031_redfix/`. El helper reutilizable está en HIRES_keck_shared/hires_makee_recovery/red_orientation.py; la transformación es explícita para esta campaña, no una regla automática para todas las fechas futuras.

Handle y postprocessing usan la versión base vigente, rechazo error_aware y frozen_overlap. Los experimentos interactivos no se adoptan automáticamente. El resultado automático aún requiere revisar RV, líneas, órdenes débiles y normalización, especialmente en extremos rojos y regiones telúricas.

La tercera etapa solo dispone por ahora de parámetros locales para ye_10464 (Teff 5410.158 K, log g 2.723, [Fe/H] −2.714). Su síntesis usa [C/Fe]=0 por defecto, no medido. Los demás objetos procesables, incluido J0815, necesitan una entrada de parámetros o un catálogo actualizado; véase third_stage_catalog_check.json. No se inventan parámetros para completar el paso.
''')
p=R/'documentation/campaign_20261031.md';p.write_text('> SUPERSEDED: use [the CCD3 orientation-corrected campaign](campaign_20261031_redfix.md).\n\n'+p.read_text())
print('Documentation and current indexes updated')
