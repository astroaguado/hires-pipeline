from pathlib import Path
import json,sys
import reduction as b
sys.path.insert(0,str(b.SH));import hires_trace_plots as tr
P=b.P
red={x['exposure']:x for x in json.loads((P/'red_results.json').read_text())}
for case in map(Path,json.loads((P/'cases.json').read_text())):
 cfg=json.loads((case/'config.json').read_text())
 for exp in cfg['allowed_base_exposures']:
  cfg['trace_plot_sources'][exp]['ccd2']=str(P/'makee_work'/exp/'green_full')
  w=Path(red[exp]['flux']).parent
  for name in ['obj','star','bias','flat','arc']:
   dest=w/(name+'.fits')
   if not dest.exists():dest.symlink_to((w.parent/'red_full'/(name+'.fits')).resolve())
  cfg['trace_plot_sources'][exp]['ccd3']=str(w)
 cfg['trace_plot_roots']=[str(P)]
 (case/'config.json').write_text(json.dumps(cfg,indent=2))
 config=b.base.build_config(**cfg);b.base.apply_runtime_config(config);tree=b.base.inspect_makee_tree(Path(cfg['base_path']),cfg['dates'],cfg['ccds']);tree=b.base.filter_tree_to_allowed_exposures(tree,cfg['allowed_base_exposures']);tr.generate(tree,config,cfg['target_label']);print('TRACE QA',case.parent.name,flush=True)
