"""Study ablation kernel from the authors’ archived run_bdsr_ablation_sensitivity.py.
Only the cache tie ordering has been fixed to reproduce the development platform.
"""
from service import np
from src.network_model import weights
from constructive_observers import _weighted_huber_center

def run_bdsr_variant(obs, cfg, *, decoupled_drift=True, precision_weighted=True,
                     drift_reset=True, async_window=0, kappa=2.5,
                     drift_scale_ratio=0.5, drift_gate_mult=1.5,
                     slope_tol_floor=6.0, async_drift_prop_sd=0.25,
                     needed_steps=3):
    """Parametric configurable variant of BDSR/BDSR-Async strictly for Dev/Val ablation."""
    ij = np.asarray(obs['ij'], dtype=int)
    i, j = ij
    n = int(ij.max() + 1)
    K, m = len(obs['time_s']), len(i)
    ac = cfg['algorithm']

    alpha = float(ac['alpha'])
    scale_floor = float(ac['scale_floor_ns'])
    drift_scale_floor = float(drift_scale_ratio) * scale_floor
    drift_gate = float(drift_gate_mult) * scale_floor
    slope_tol = max(3.0 * scale_floor, float(slope_tol_floor))
    acq_steps = int(ac['acquisition_steps'])
    jump_thr = float(ac['jump_threshold_ns'])
    noise_mult = float(ac.get('recovery_noise_sigma', 6.0))
    vote_frac = float(ac.get('recovery_vote_fraction', 0.6))
    min_neighbors = int(ac['min_vote_neighbors'])
    needed = int(needed_steps)
    max_gap = int(ac['history_max_gap_steps'])
    prob_steps = int(ac['probation_steps'])

    avail_all = np.asarray(obs['available'], dtype=bool)
    z_all = np.asarray(obs['z'], dtype=float)
    sigma_all = np.asarray(obs['sigma'], dtype=float)
    geom_all = np.asarray(obs['geom'], dtype=float)
    hw_all = np.asarray(obs['hw'], dtype=float)

    hat = np.zeros((n, 2), dtype=float)
    prev = np.zeros(m, dtype=float)
    prev_variance = np.zeros(m, dtype=float)
    prevk = np.full(m, -10000, dtype=int)
    quarantined = np.zeros(n, dtype=bool)
    streak = np.zeros(n, dtype=int)
    probation = np.zeros(n, dtype=int)
    confidence = np.full(n, 400.0, dtype=float)
    confidence_d = np.full(n, 400.0, dtype=float)

    q_center_hist = np.zeros((n, max(needed, 2)), dtype=float)
    q_epoch_hist = np.full((n, max(needed, 2)), -10000, dtype=int)

    buf_k = np.full(m, -10000, dtype=int)
    buf_z = np.zeros(m, dtype=float)
    buf_var = np.zeros(m, dtype=float)
    buf_pred_i0 = np.zeros(m, dtype=float)
    buf_pred_j0 = np.zeros(m, dtype=float)
    buf_pred_i1 = np.zeros(m, dtype=float)
    buf_pred_j1 = np.zeros(m, dtype=float)
    buf_change_sign = np.zeros(m, dtype=np.int8)
    node_last_reset_k = np.full(n, -10000, dtype=int)
    node_det_k = np.full(n, -10000, dtype=int)
    node_jump_start_k = np.full(n, -10000, dtype=int)
    node_pre_jump_d = np.zeros(n, dtype=float)

    inc_edges = [np.flatnonzero((i == u) | (j == u)) for u in range(n)]
    inc_other = [np.where(i[es] == u, j[es], i[es]) for u, es in enumerate(inc_edges)]
    inc_sign = [np.where(i[es] == u, 1.0, -1.0) for u, es in enumerate(inc_edges)]

    trajectory = np.zeros((K, n, 2), dtype=float)
    scale_floor_sq = scale_floor * scale_floor
    drift_floor_sq = drift_scale_floor * drift_scale_floor
    conf_floor = 0.5 * scale_floor_sq
    conf_d_floor = 0.5 * drift_floor_sq

    for k in range(K):
        predicted = hat.copy()
        predicted[:, 0] += predicted[:, 1]
        a = avail_all[k]
        z = np.zeros(m, dtype=float)
        budget = np.zeros(m, dtype=float)
        if np.any(a):
            z[a] = z_all[k, a]
            sa, ga, ha = sigma_all[k, a], geom_all[k, a], hw_all[k, a]
            budget[a] = sa * sa + ga * ga + ha * ha

        gap = k - prevk
        valid = a & (gap > 0) & (gap <= max_gap)
        y = np.zeros((m, 2), dtype=float)
        y[:, 0] = z
        if np.any(valid):
            y[valid, 1] = (z[valid] - prev[valid]) / gap[valid]
        residual = y - (predicted[i] - predicted[j])

        short_now = valid & (gap <= 2)
        change_now = (z - prev) - (predicted[i, 1] - predicted[j, 1]) * gap
        thr_now = np.maximum(jump_thr, noise_mult * np.sqrt(budget + prev_variance))
        pos_now = short_now & (change_now > thr_now)
        neg_now = short_now & (change_now < -thr_now)

        if async_window > 0 and np.any(a):
            short_async = valid & (gap <= max_gap)
            thr_async = np.maximum(
                jump_thr,
                noise_mult * np.sqrt(budget + prev_variance + (async_drift_prop_sd * np.maximum(gap - 1, 0)) ** 2),
            )
            pos_async = short_async & (change_now > thr_async)
            neg_async = short_async & (change_now < -thr_async)
            buf_k[a] = k
            buf_z[a] = z[a]
            buf_var[a] = budget[a]
            buf_pred_i0[a] = predicted[i[a], 0]
            buf_pred_j0[a] = predicted[j[a], 0]
            buf_pred_i1[a] = predicted[i[a], 1]
            buf_pred_j1[a] = predicted[j[a], 1]
            buf_change_sign[a] = 0
            buf_change_sign[pos_async] = 1
            buf_change_sign[neg_async] = -1

        if k >= acq_steps:
            counts = np.bincount(i[short_now], minlength=n) + np.bincount(j[short_now], minlength=n)
            posvotes = np.bincount(i[pos_now], minlength=n) + np.bincount(j[neg_now], minlength=n)
            negvotes = np.bincount(i[neg_now], minlength=n) + np.bincount(j[pos_now], minlength=n)
            votes = np.maximum(posvotes, negvotes)
            detected = ((votes >= min_neighbors) & (votes >= vote_frac * np.maximum(counts, 1))
                        & ~quarantined & (probation == 0))
            for node in np.flatnonzero(detected):
                es = inc_edges[node]
                es = es[short_now[es]]
                other = np.where(i[es] == node, j[es], i[es])
                es = es[~quarantined[other]]
                if len(es) < min_neighbors:
                    detected[node] = False
                    continue
                other = np.where(i[es] == node, j[es], i[es])
                sign = np.where(i[es] == node, 1.0, -1.0)
                offset = predicted[other, 0] + sign * z[es] - predicted[node, 0]
                uncertainty = np.sqrt(budget[es])
                if precision_weighted:
                    center = _weighted_huber_center(offset, 1.0 / (1.0 + budget[es]), scale_floor, kappa)
                else:
                    center = float(np.median(offset))
                compatible = np.abs(offset - center) <= np.maximum(scale_floor, 3.0 * uncertainty)
                phase_thr = max(jump_thr, 3.0 * float(np.median(uncertainty)))
                direction = 1 if posvotes[node] >= negvotes[node] else -1
                detected[node] = (direction * center > phase_thr and compatible.sum() >= min_neighbors
                                  and compatible.sum() >= vote_frac * len(es))

            if async_window > 0 and np.any(a):
                active_nodes = np.unique(ij[:, a].ravel())
                for node in active_nodes:
                    if quarantined[node] or probation[node] > 0 or detected[node]:
                        continue
                    if counts[node] >= min_neighbors:
                        continue
                    es = inc_edges[node]; other = inc_other[node]; sign = inc_sign[node]
                    age = k - buf_k[es]
                    fresh_buf = ((age >= 0) & (age < async_window) & (buf_k[es] > node_last_reset_k[node])
                                 & (buf_k[es] > node_last_reset_k[other]) & ~quarantined[other])
                    if fresh_buf.sum() < min_neighbors:
                        continue
                    es_b = es[fresh_buf]; sign_b = sign[fresh_buf]; age_b = age[fresh_buf]; ks_b = buf_k[es_b]
                    order = np.argsort(-ks_b, kind='stable')
                    es_b, sign_b, age_b, ks_b = es_b[order], sign_b[order], age_b[order], ks_b[order]
                    evote = sign_b * buf_change_sign[es_b]
                    if evote[0] == 0:
                        continue
                    dir0 = int(np.sign(evote[0]))
                    sub_es = es_b[:min_neighbors]; sub_sign = sign_b[:min_neighbors]
                    sub_age = age_b[:min_neighbors]; sub_ks = ks_b[:min_neighbors]
                    if np.sum(evote[:min_neighbors] == dir0) < min_neighbors:
                        continue
                    oldest_e = sub_es[-1]
                    d_ref = float(buf_pred_i1[oldest_e] if i[oldest_e] == node else buf_pred_j1[oldest_e])
                    pred_other_ke = np.where(i[sub_es] == node, buf_pred_j0[sub_es], buf_pred_i0[sub_es])
                    implied_phi_k = pred_other_ke + sub_sign * buf_z[sub_es] + d_ref * sub_age
                    offset_b = implied_phi_k - predicted[node, 0]
                    unc_b = np.sqrt(buf_var[sub_es] + (async_drift_prop_sd * sub_age) ** 2)
                    center_b = (_weighted_huber_center(offset_b, 1.0 / (1.0 + unc_b * unc_b), scale_floor, kappa)
                                if precision_weighted else float(np.median(offset_b)))
                    comp_b = np.abs(offset_b - center_b) <= np.maximum(scale_floor, 3.0 * unc_b)
                    phase_thr_b = max(jump_thr, 3.0 * float(np.median(unc_b)))
                    if dir0 * center_b > phase_thr_b and comp_b.sum() >= min_neighbors:
                        detected[node] = True
                        node_jump_start_k[node] = int(sub_ks.min())
                        node_pre_jump_d[node] = d_ref

            quarantined |= detected
            streak[detected] = 0
            node_det_k[detected] = k

        quarantine_snapshot = quarantined.copy()
        ready = np.zeros(n, dtype=bool)
        centers = np.zeros(n, dtype=float)
        drift_candidates = np.full(n, np.nan, dtype=float)

        for node in np.flatnonzero(quarantine_snapshot):
            es = inc_edges[node]; other = inc_other[node]; sign = inc_sign[node]
            sync_mask = valid[es] & ~quarantine_snapshot[other]
            if sync_mask.sum() >= min_neighbors:
                es_u = es[sync_mask]; other_u = other[sync_mask]; sign_u = sign[sync_mask]
                cands = predicted[other_u, 0] + sign_u * z[es_u]
                inv_v = (1.0 / (1.0 + budget[es_u])) if precision_weighted else None
                centers[node] = _weighted_huber_center(cands, inv_v, scale_floor, kappa)
                if streak[node] < q_center_hist.shape[1]:
                    q_center_hist[node, streak[node]] = centers[node]
                    q_epoch_hist[node, streak[node]] = k
                else:
                    q_center_hist[node, :-1] = q_center_hist[node, 1:]
                    q_epoch_hist[node, :-1] = q_epoch_hist[node, 1:]
                    q_center_hist[node, -1] = centers[node]
                    q_epoch_hist[node, -1] = k
                streak[node] += 1
                if streak[node] >= needed:
                    ready[node] = True
                    if drift_reset and needed >= 3:
                        c0, c1, c2 = q_center_hist[node, 0], q_center_hist[node, 1], q_center_hist[node, 2]
                        t0, t1, t2 = q_epoch_hist[node, 0], q_epoch_hist[node, 1], q_epoch_hist[node, 2]
                        if t2 > t1 > t0:
                            d01 = (c1 - c0) / (t1 - t0); d12 = (c2 - c1) / (t2 - t1); d02 = (c2 - c0) / (t2 - t0)
                            if abs(d12 - d01) <= slope_tol:
                                drift_candidates[node] = d02
            elif async_window > 0:
                age = k - buf_k[es]
                start_k = max(node_jump_start_k[node], node_det_k[node] - async_window + 1)
                post_mask = ((buf_k[es] >= start_k) & (age >= 0) & (age <= max(async_window, 8))
                             & ~quarantine_snapshot[other])
                has_post_det = np.any(post_mask & (buf_k[es] > node_det_k[node]))
                if post_mask.sum() >= min_neighbors and has_post_det:
                    es_u = es[post_mask]; sign_u = sign[post_mask]; age_u = age[post_mask]
                    d_ref = node_pre_jump_d[node]
                    pred_other_ke = np.where(i[es_u] == node, buf_pred_j0[es_u], buf_pred_i0[es_u])
                    cands = pred_other_ke + sign_u * buf_z[es_u] + d_ref * age_u
                    unc_u = np.sqrt(buf_var[es_u] + (async_drift_prop_sd * age_u) ** 2)
                    centers[node] = _weighted_huber_center(cands, 1.0 / (1.0 + unc_u * unc_u) if precision_weighted else None, scale_floor, kappa)
                    if drift_reset:
                        drift_candidates[node] = d_ref
                    ready[node] = True
                elif k - node_det_k[node] > max(async_window + 4, 10):
                    quarantined[node] = False; streak[node] = 0
            else:
                streak[node] = 0

        gap_pos = np.maximum(gap, 1)
        gap_sq = gap_pos * gap_pos
        variance = budget * (1.0 + 2.0 / gap_sq) * 0.5
        predscale = np.maximum(confidence[i] + confidence[j], scale_floor_sq)
        scale_v = variance + predscale

        admitted_now = valid & ~quarantine_snapshot[i] & ~quarantine_snapshot[j]
        reset_edge = ready[i] | ready[j]
        admitted_now &= ~reset_edge

        g_phase = np.ones(m, dtype=float)
        g_drift = np.ones(m, dtype=float)
        if np.any(admitted_now):
            r_adm = residual[admitted_now]
            t_p = np.linalg.norm(r_adm, axis=1) / np.sqrt(scale_v[admitted_now])
            g_phase[admitted_now] = np.minimum(1.0, kappa / np.maximum(t_p, 1e-12))
            if decoupled_drift:
                var_d = (budget[admitted_now] + prev_variance[admitted_now]) / gap_sq[admitted_now]
                predscale_d = np.maximum(confidence_d[i[admitted_now]] + confidence_d[j[admitted_now]], drift_floor_sq)
                t_d = np.abs(r_adm[:, 1]) / np.sqrt(var_d + predscale_d)
                g_drift[admitted_now] = np.minimum(1.0, kappa / np.maximum(np.maximum(t_d, t_p), 1e-12))
            else:
                g_drift[admitted_now] = g_phase[admitted_now]

        ramp = np.minimum(1.0 - probation[i] / (prob_steps + 1), 1.0 - probation[j] / (prob_steps + 1))
        base = ramp * admitted_now
        w_p = weights(base * g_phase, ij, n)
        w_d = weights(base * g_drift, ij, n) if decoupled_drift else w_p

        val_p = alpha * w_p * residual[:, 0]
        val_d = alpha * w_d * residual[:, 1]
        update = np.zeros((n, 2), dtype=float)
        np.add.at(update[:, 0], i, val_p); np.add.at(update[:, 0], j, -val_p)
        np.add.at(update[:, 1], i, val_d); np.add.at(update[:, 1], j, -val_d)
        hat = predicted + update

        if np.any(ready):
            hat[ready, 0] = centers[ready]
            hat[ready, 1] = predicted[ready, 1]
            if drift_reset:
                for node in np.flatnonzero(ready):
                    dc = drift_candidates[node]
                    if np.isfinite(dc):
                        if (async_window > 0 and streak[node] < needed) or abs(dc - predicted[node, 1]) > drift_gate:
                            hat[node, 1] = dc
            quarantined[ready] = False
            node_last_reset_k[ready] = k

        confidence = np.maximum(conf_floor, 0.9 * confidence + 0.1 * np.sum(update * update, axis=1))
        confidence_d = np.maximum(conf_d_floor, 0.9 * confidence_d + 0.1 * (update[:, 1] * update[:, 1]))
        prevk[reset_edge] = -10000
        if np.any(a):
            prev[a] = z[a]; prev_variance[a] = budget[a]; prevk[a] = k
        probation = np.maximum(probation - 1, 0)
        probation[ready] = prob_steps
        streak[ready] = 0
        trajectory[k] = hat
    return trajectory
