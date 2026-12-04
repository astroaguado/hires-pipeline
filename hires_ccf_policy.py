"""Per-CCD template CCF selection with explicit same-exposure blue fallback."""
import numpy as np

def select(detail, config):
    tol=float(config.get('rv_ccd_fallback_threshold',15.))
    loa=detail.get('loa_vrad')
    if loa is not None and not np.isfinite(loa):loa=None
    def finite(v):return v is not None and np.isfinite(v) and abs(v)<=1000
    def choose(info, blue=None):
        p,s=info.get('primary_rv'),info.get('secondary_rv')
        candidates=[(role,v) for role,v in [('primary',p),('secondary',s)] if finite(v)]
        if len(candidates)==2 and abs(p-s)<=tol:return p,'primary','own_ccd_templates_agree'
        if candidates:
            # LOA helps resolve a disagreement; it never vetoes agreeing templates.
            for ref,label in [(loa,'loa'),(blue,'blue_consistency')]:
                if ref is not None:
                    near=[(role,v) for role,v in candidates if abs(v-ref)<=tol]
                    if near:
                        role,v=min(near,key=lambda a:abs(a[1]-ref));return v,role,'own_ccd_selected_using_'+label
            if len(candidates)==1 and (blue is None or abs(candidates[0][1]-blue)<=tol):
                role,v=candidates[0];return v,role,'own_ccd_single_template'
        if blue is not None:return blue,'same_exposure_ccd1','donated_blue_no_reliable_local_ccf'
        return None,'excluded','unresolved_template_disagreement' if candidates else 'no_valid_ccf'
    for exp,arms in detail['exposures'].items():
        blue=None
        for ccd in ['ccd1','ccd2','ccd3']:
            if ccd not in arms:continue
            info=arms[ccd]
            if ccd != 'ccd1' and ccd in config.get('rv_force_from_ccd1', []):
                rv=blue
                source='same_exposure_ccd1' if blue is not None else 'excluded'
                reason='forced_blue_unreliable_local_ccf' if blue is not None else 'forced_blue_missing_donor'
            else:
                rv,source,reason=choose(info,blue if ccd!='ccd1' else None)
            info.update(chosen_rv=rv,chosen_source=source,decision=reason,anchor_rv=blue if ccd!='ccd1' else None)
            if ccd=='ccd1':blue=rv
    # Explicit per-exposure donor overrides are resolved from the completed
    # selection, so CCD1 may use CCD2 without depending on iteration order.
    for exp, mapping in config.get('rv_donors_by_exposure', {}).items():
        if exp not in detail['exposures']:
            raise ValueError(f'RV donor override exposure missing: {exp}')
        arms = detail['exposures'][exp]
        import copy
        before = copy.deepcopy(arms)
        for target, donor in mapping.items():
            value = before.get(donor, {}).get('chosen_rv')
            if target not in arms or target == donor or not finite(value):
                raise ValueError(f'Invalid explicit RV donor: {exp} {target} <- {donor}')
            arms[target]['before_donor_override'] = before[target]
            arms[target].update(chosen_rv=float(value), chosen_source='same_exposure_'+donor,
                                decision='explicit_user_donor_'+donor, anchor_rv=float(value))
    detail['selection_policy']='per_ccd_ccf_blue_fallback'
    return detail
