"""Inputs of the nominal test from diagnose_dkcf_divergence.py."""
from service import PKG as PUB, PROC, np
import json
from dynamic_link_transport import simulate_delivery
from product_observations import make_raw, topology

def main():
    proto = json.loads((PUB / 'configs/dynamic_development_protocol.json').read_text(encoding='utf-8'))
    cfg = proto['base_configuration']
    with np.load(PROC / 'code_development/20250710_galileo.npz', allow_pickle=False) as f:
        product = {k: f[k] for k in ('x', 'time_s', 'positions_km', 'satellites')}
    pairs, visible, distance = topology(product['positions_km'], cfg['public_protocol']['neighbors'], 6371.0)
    sc = next(s for s in proto['scenarios'] if s['name'] == 'normal')
    seed_day = 20250710 * 10 + 2
    raw = make_raw(cfg, seed_day, sc, 0, product)
    du = np.random.default_rng(np.random.SeedSequence([cfg['experiment_seed'], seed_day, 0, 260])).random(visible.shape)
    deliv = simulate_delivery(pairs, raw['x'].shape[1], raw['time_s'], visible, distance,
                              raw['available'], raw['z'], raw['sigma'], proto['modes']['T0_geometry'], du)
    obs = dict(ij=pairs, time_s=raw['time_s'], available=deliv['available'],
               z=deliv['z'], sigma=deliv['sigma'],
               geom=np.zeros_like(deliv['sigma']), hw=np.zeros_like(deliv['sigma']))

    return obs, raw
