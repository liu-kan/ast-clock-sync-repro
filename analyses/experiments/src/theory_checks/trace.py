"""Trace adapted from the project archive verify_bdsr_theory.py. Called via audit.reset_table.
Historical synthetic checks are distinct from the new contraction proof.
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

from service import PKG as PUB, PROC
from src.network_model import weights, laplacian
from constructive_observers import LOCKED_CONFIG, _weighted_huber_center
from dynamic_link_transport import simulate_delivery
from product_observations import make_raw, topology


def run_bdsr_with_theory_trace(obs, cfg, x_true_raw, beta_raw, method='bdsr'):
    """Exact instrumented replica of ``constructive_observers._run_core``."""
    spec = LOCKED_CONFIG[method]
    async_window = int(spec['async_window'])
    async_drift_prop_sd = float(spec['async_drift_prop_sd'])
    precision_weighted = bool(spec['precision_weighted_center'])

    ij = np.asarray(obs['ij'], dtype=int)
    i, j = ij
    n = int(ij.max() + 1)
    K, m = len(obs['time_s']), len(i)
    ac = cfg['algorithm']
    scale = float(cfg['public_protocol']['reference_ns'])

    alpha = float(ac['alpha'])
    kappa = float(ac['huber_kappa'])
    scale_floor = float(ac['scale_floor_ns'])
    drift_scale_floor = float(spec['drift_scale_floor_ratio']) * scale_floor
    drift_gate = float(spec['drift_release_gate_floor_multiple']) * scale_floor
    slope_tol = max(float(spec['drift_slope_consistency_floor_multiple']) * scale_floor, 6.0)
    acq_steps = int(ac['acquisition_steps'])
    jump_thr = float(ac['jump_threshold_ns'])
    noise_mult = float(ac.get('recovery_noise_sigma', 6.0))
    vote_frac = float(ac.get('recovery_vote_fraction', 0.6))
    min_neighbors = int(ac['min_vote_neighbors'])
    needed = int(ac['quarantine_steps'])
    max_gap = int(ac['history_max_gap_steps'])
    prob_steps = int(ac['probation_steps'])

    avail_all = np.asarray(obs['available'], dtype=bool)
    z_all = np.asarray(obs['z'], dtype=float)
    sigma_all = np.asarray(obs['sigma'], dtype=float)
    geom_all = np.asarray(obs['geom'], dtype=float)
    hw_all = np.asarray(obs['hw'], dtype=float)

    # Zero-mean projected reference clock trajectory (normalized units; step = dt)
    b_true = x_true_raw[:, :, 0] / scale
    b_true = b_true - b_true.mean(axis=1, keepdims=True)
    d_true = np.zeros_like(b_true)
    d_true[1:] = b_true[1:] - b_true[:-1]
    c_true = np.zeros_like(b_true)
    c_true[1:] = d_true[1:] - d_true[:-1]  # c_{k-1} stored at index k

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
    buf_pred_mean = np.zeros(m, dtype=float)  # common-mode estimator gauge h_bar(k_e)
    buf_change_sign = np.zeros(m, dtype=np.int8)
    node_last_reset_k = np.full(n, -10000, dtype=int)
    node_det_k = np.full(n, -10000, dtype=int)
    node_jump_start_k = np.full(n, -10000, dtype=int)
    node_pre_jump_d = np.zeros(n, dtype=float)

    inc_edges = [np.flatnonzero((i == u) | (j == u)) for u in range(n)]
    inc_other = [np.where(i[es] == u, j[es], i[es]) for u, es in enumerate(inc_edges)]
    inc_sign = [np.where(i[es] == u, 1.0, -1.0) for u, es in enumerate(inc_edges)]

    scale_floor_sq = scale_floor * scale_floor
    drift_floor_sq = drift_scale_floor * drift_scale_floor
    conf_floor = 0.5 * scale_floor_sq
    conf_d_floor = 0.5 * drift_floor_sq

    B = np.zeros((n, m), dtype=float)
    B[i, np.arange(m)] = 1.0
    B[j, np.arange(m)] = -1.0

    max_prop1_p_resid = 0.0
    max_prop1_d_resid = 0.0
    max_lp_eig = 0.0
    max_ld_eig = 0.0
    prop2_checks = 0
    prop2_violations = 0
    prop3_checks = 0
    prop3_violations = 0
    thm2_records = []

    e_prev = hat[:, 0] - b_true[0]
    e_prev -= e_prev.mean()
    delta_prev = hat[:, 1] - d_true[0]
    delta_prev -= delta_prev.mean()

    hat_hist = np.zeros((K, n, 2), dtype=float)
    pred_hist = np.zeros((K, n, 2), dtype=float)
    c_center_eps = np.full((K, n), np.nan, dtype=float)  # centered error of centers[node]

    def _audit_thm2_candidates(stage, u_node, sub_edges, sub_signs, sub_ages, sub_ks, cands_vec, d_ref_val):
        for e_idx, sgn, tau_i, k_src, cand_val in zip(sub_edges, sub_signs, sub_ages, sub_ks, cands_vec):
            tau = int(tau_i)
            k_e = int(k_src)
            v_node = int(j[e_idx] if i[e_idx] == u_node else i[e_idx])
            h_ke = float(buf_pred_mean[e_idx])
            emp_err = abs(float(cand_val) - h_ke - float(b_true[k, u_node]))
            e_v_pred_ke = abs((float(buf_pred_j0[e_idx] if i[e_idx] == u_node else buf_pred_i0[e_idx]) - h_ke) - float(b_true[k_e, v_node]))
            z_src_err = abs(float(buf_z[e_idx]) - (float(b_true[k_e, i[e_idx]]) - float(b_true[k_e, j[e_idx]])))
            drift_mismatch = tau * abs(float(d_ref_val) - float(d_true[k, u_node]))
            if tau <= 1:
                curv_term = 0.0
            else:
                ec_u = np.max(np.abs(c_true[k_e + 2:k + 1, u_node])) if (k_e + 2 <= k) else 0.0
                curv_term = 0.5 * tau * (tau - 1) * float(ec_u)
            bnd = e_v_pred_ke + z_src_err + drift_mismatch + curv_term
            viol = int(emp_err > bnd + 1e-10)
            thm2_records.append(dict(
                stage=stage, k=k, tau=tau, node=int(u_node), edge=int(e_idx),
                emp_ns=emp_err * scale, bnd_ns=bnd * scale,
                curv_ns=curv_term * scale, violation=viol,
            ))

    for k in range(K):
        predicted = hat.copy()
        predicted[:, 0] += predicted[:, 1]
        pred_hist[k] = predicted
        pred_mean_k = float(predicted[:, 0].mean())

        a = avail_all[k]
        z = np.zeros(m, dtype=float)
        budget = np.zeros(m, dtype=float)
        if np.any(a):
            z[a] = z_all[k, a]
            budget[a] = sigma_all[k, a] ** 2 + geom_all[k, a] ** 2 + hw_all[k, a] ** 2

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
            buf_pred_mean[a] = pred_mean_k
            buf_change_sign[a] = 0
            buf_change_sign[pos_async] = 1
            buf_change_sign[neg_async] = -1

        if k >= acq_steps:
            counts = np.bincount(i[short_now], minlength=n) + np.bincount(j[short_now], minlength=n)
            posvotes = np.bincount(i[pos_now], minlength=n) + np.bincount(j[neg_now], minlength=n)
            negvotes = np.bincount(i[neg_now], minlength=n) + np.bincount(j[pos_now], minlength=n)
            votes = np.maximum(posvotes, negvotes)
            detected = (
                (votes >= min_neighbors)
                & (votes >= vote_frac * np.maximum(counts, 1))
                & ~quarantined
                & (probation == 0)
            )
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
                center = _weighted_huber_center(offset, 1.0 / (1.0 + budget[es]), scale_floor, kappa) if precision_weighted else float(np.median(offset))
                compatible = np.abs(offset - center) <= np.maximum(scale_floor, 3.0 * uncertainty)
                phase_thr = max(jump_thr, 3.0 * float(np.median(uncertainty)))
                direction = 1 if posvotes[node] >= negvotes[node] else -1
                detected[node] = (direction * center > phase_thr and compatible.sum() >= min_neighbors and compatible.sum() >= vote_frac * len(es))

            if async_window > 0 and np.any(a):
                active_nodes = np.unique(ij[:, a].ravel())
                for node in active_nodes:
                    if quarantined[node] or probation[node] > 0 or detected[node]:
                        continue
                    if counts[node] >= min_neighbors:
                        continue
                    es = inc_edges[node]
                    other = inc_other[node]
                    sign = inc_sign[node]
                    age = k - buf_k[es]
                    fresh_buf = (
                        (age >= 0) & (age < async_window)
                        & (buf_k[es] > node_last_reset_k[node])
                        & (buf_k[es] > node_last_reset_k[other])
                        & ~quarantined[other]
                    )
                    if fresh_buf.sum() < min_neighbors:
                        continue
                    es_b, sign_b, age_b, ks_b = es[fresh_buf], sign[fresh_buf], age[fresh_buf], buf_k[es[fresh_buf]]
                    order = np.argsort(-ks_b)
                    es_b, sign_b, age_b, ks_b = es_b[order], sign_b[order], age_b[order], ks_b[order]
                    evote = sign_b * buf_change_sign[es_b]
                    if evote[0] == 0:
                        continue
                    dir0 = int(np.sign(evote[0]))
                    sub_es, sub_sign, sub_age, sub_ks = es_b[:min_neighbors], sign_b[:min_neighbors], age_b[:min_neighbors], ks_b[:min_neighbors]
                    if np.sum(evote[:min_neighbors] == dir0) < min_neighbors:
                        continue
                    oldest_e = sub_es[-1]
                    d_ref = float(buf_pred_i1[oldest_e] if i[oldest_e] == node else buf_pred_j1[oldest_e])
                    pred_other_ke = np.where(i[sub_es] == node, buf_pred_j0[sub_es], buf_pred_i0[sub_es])
                    implied_phi_k = pred_other_ke + sub_sign * buf_z[sub_es] + d_ref * sub_age
                    _audit_thm2_candidates('detect', node, sub_es, sub_sign, sub_age, sub_ks, implied_phi_k, d_ref)
                    offset_b = implied_phi_k - predicted[node, 0]
                    unc_b = np.sqrt(buf_var[sub_es] + (async_drift_prop_sd * sub_age) ** 2)
                    center_b = _weighted_huber_center(offset_b, 1.0 / (1.0 + unc_b * unc_b), scale_floor, kappa) if precision_weighted else float(np.median(offset_b))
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
            es = inc_edges[node]
            other = inc_other[node]
            sign = inc_sign[node]
            sync_mask = valid[es] & ~quarantine_snapshot[other]
            if sync_mask.sum() >= min_neighbors:
                es_u, other_u, sign_u = es[sync_mask], other[sync_mask], sign[sync_mask]
                cands = predicted[other_u, 0] + sign_u * z[es_u]
                inv_v = (1.0 / (1.0 + budget[es_u])) if precision_weighted else None
                centers[node] = _weighted_huber_center(cands, inv_v, scale_floor, kappa)
                c_center_eps[k, node] = (centers[node] - pred_mean_k) - b_true[k, node]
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
                    if needed >= 3:
                        c0, c1, c2 = q_center_hist[node, 0], q_center_hist[node, 1], q_center_hist[node, 2]
                        t0, t1, t2 = int(q_epoch_hist[node, 0]), int(q_epoch_hist[node, 1]), int(q_epoch_hist[node, 2])
                        if t2 > t1 > t0:
                            d01 = (c1 - c0) / (t1 - t0)
                            d12 = (c2 - c1) / (t2 - t1)
                            d02 = (c2 - c0) / (t2 - t0)
                            if abs(d12 - d01) <= slope_tol:
                                drift_candidates[node] = d02
                                # Verify Proposition 3 deterministic secant bound at actual release
                                eps2 = abs(c_center_eps[t2, node])
                                eps0 = abs(c_center_eps[t0, node])
                                h_shift = float(pred_hist[t2, :, 0].mean() - pred_hist[t0, :, 0].mean())
                                c_bar = float(np.max(np.abs(c_true[t0 + 2:t2 + 1, node]))) if t2 >= t0 + 2 else 0.0
                                emp_sec = abs((d02 - h_shift / (t2 - t0)) - d_true[t2, node])
                                bnd_sec = (eps2 + eps0) / (t2 - t0) + 0.5 * (t2 - t0 - 1) * c_bar
                                prop3_checks += 1
                                if emp_sec > bnd_sec + 1e-10:
                                    prop3_violations += 1
            elif async_window > 0:
                age = k - buf_k[es]
                start_k = max(node_jump_start_k[node], node_det_k[node] - async_window + 1)
                post_mask = (
                    (buf_k[es] >= start_k) & (age >= 0) & (age <= max(async_window, 8)) & ~quarantine_snapshot[other]
                )
                has_post_det = np.any(post_mask & (buf_k[es] > node_det_k[node]))
                if post_mask.sum() >= min_neighbors and has_post_det:
                    es_u, sign_u, age_u = es[post_mask], sign[post_mask], age[post_mask]
                    ks_u = buf_k[es_u]
                    d_ref = node_pre_jump_d[node]
                    pred_other_ke = np.where(i[es_u] == node, buf_pred_j0[es_u], buf_pred_i0[es_u])
                    cands = pred_other_ke + sign_u * buf_z[es_u] + d_ref * age_u
                    _audit_thm2_candidates('release', node, es_u, sign_u, age_u, ks_u, cands, d_ref)
                    unc_u = np.sqrt(buf_var[es_u] + (async_drift_prop_sd * age_u) ** 2)
                    centers[node] = _weighted_huber_center(cands, 1.0 / (1.0 + unc_u * unc_u), scale_floor, kappa)
                    drift_candidates[node] = d_ref
                    ready[node] = True
                elif k - node_det_k[node] > max(async_window + 4, 10):
                    quarantined[node] = False
                    streak[node] = 0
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
            var_d = (budget[admitted_now] + prev_variance[admitted_now]) / gap_sq[admitted_now]
            predscale_d = np.maximum(confidence_d[i[admitted_now]] + confidence_d[j[admitted_now]], drift_floor_sq)
            t_d = np.abs(r_adm[:, 1]) / np.sqrt(var_d + predscale_d)
            g_drift[admitted_now] = np.minimum(1.0, kappa / np.maximum(np.maximum(t_d, t_p), 1e-12))

        ramp = np.minimum(1.0 - probation[i] / (prob_steps + 1), 1.0 - probation[j] / (prob_steps + 1))
        base = ramp * admitted_now
        w_p = weights(base * g_phase, ij, n)
        w_d = weights(base * g_drift, ij, n)

        val_p = alpha * w_p * residual[:, 0]
        val_d = alpha * w_d * residual[:, 1]
        update = np.zeros((n, 2), dtype=float)
        np.add.at(update[:, 0], i, val_p)
        np.add.at(update[:, 0], j, -val_p)
        np.add.at(update[:, 1], i, val_d)
        np.add.at(update[:, 1], j, -val_d)

        hat = predicted + update
        r_p_reset = np.zeros(n, dtype=float)
        r_d_reset = np.zeros(n, dtype=float)

        if np.any(ready):
            r_p_reset[ready] = centers[ready] - predicted[ready, 0]
            hat[ready, 0] = centers[ready]
            hat[ready, 1] = predicted[ready, 1]
            for node in np.flatnonzero(ready):
                dc = drift_candidates[node]
                if np.isfinite(dc):
                    if (async_window > 0 and streak[node] < needed) or abs(dc - predicted[node, 1]) > drift_gate:
                        r_d_reset[node] = dc - predicted[node, 1]
                        hat[node, 1] = dc
            quarantined[ready] = False
            node_last_reset_k[ready] = k
        hat_hist[k] = hat

        # --- VERIFY PROPOSITION 1 (Zero double-counted curvature!) ---
        Lp = laplacian(w_p, ij, n)
        Ld = laplacian(w_d, ij, n)
        ev_p = np.linalg.eigvalsh(Lp)
        ev_d = np.linalg.eigvalsh(Ld)
        max_lp_eig = max(max_lp_eig, float(ev_p[-1]))
        max_ld_eig = max(max_ld_eig, float(ev_d[-1]))

        e_curr = hat[:, 0] - b_true[k]
        e_curr -= e_curr.mean()
        delta_curr = hat[:, 1] - d_true[k]
        delta_curr -= delta_curr.mean()

        if k >= 1:
            c_prev = c_true[k]  # d_k - d_{k-1}
            obs_err_p = np.where(a, z - (b_true[k, i] - b_true[k, j]), 0.0)
            eta_p = alpha * (B @ (w_p * obs_err_p))
            eta_p -= eta_p.mean()
            rp_cent = r_p_reset - r_p_reset.mean()
            e_rhs = (np.eye(n) - alpha * Lp) @ (e_prev + delta_prev - c_prev) + eta_p + rp_cent
            e_rhs -= e_rhs.mean()
            max_prop1_p_resid = max(max_prop1_p_resid, float(np.max(np.abs(e_curr - e_rhs))))

            # lag + bias_diff + noise_diff ONLY (NO curvature term in eta_d!)
            obs_err_d = np.zeros(m, dtype=float)
            for edge_idx in np.flatnonzero(valid):
                true_diff_k = d_true[k, i[edge_idx]] - d_true[k, j[edge_idx]]
                obs_err_d[edge_idx] = y[edge_idx, 1] - true_diff_k
            eta_d = alpha * (B @ (w_d * obs_err_d))
            eta_d -= eta_d.mean()
            rd_cent = r_d_reset - r_d_reset.mean()
            delta_rhs = (np.eye(n) - alpha * Ld) @ (delta_prev - c_prev) + eta_d + rd_cent
            delta_rhs -= delta_rhs.mean()
            max_prop1_d_resid = max(max_prop1_d_resid, float(np.max(np.abs(delta_curr - delta_rhs))))

            # --- VERIFY PROPOSITION 2 ---
            if not np.any(ready) and np.linalg.norm(e_prev) > 1e-9:
                u_pred = e_prev + delta_prev - c_prev
                u_norm = float(np.linalg.norm(u_pred))
                if u_norm > 1e-9:
                    rho_u = float((u_pred @ Lp @ u_pred) / (u_norm * u_norm))
                    lam_max = float(ev_p[-1])
                    contr_factor = np.sqrt(max(0.0, 1.0 - alpha * (2.0 - alpha * lam_max) * rho_u))
                    rhs_bound = contr_factor * u_norm + float(np.linalg.norm(eta_p))
                    lhs_val = float(np.linalg.norm(e_curr))
                    prop2_checks += 1
                    if lhs_val > rhs_bound + 1e-10:
                        prop2_violations += 1

        e_prev = e_curr
        delta_prev = delta_curr
        confidence = np.maximum(conf_floor, 0.9 * confidence + 0.1 * np.sum(update * update, axis=1))
        confidence_d = np.maximum(conf_d_floor, 0.9 * confidence_d + 0.1 * (update[:, 1] * update[:, 1]))
        prevk[reset_edge] = -10000
        if np.any(a):
            prev[a] = z[a]
            prev_variance[a] = budget[a]
            prevk[a] = k
        probation = np.maximum(probation - 1, 0)
        probation[ready] = prob_steps
        streak[ready] = 0

    df_t2 = pd.DataFrame(thm2_records) if thm2_records else pd.DataFrame(columns=['stage', 'k', 'tau', 'node', 'edge', 'emp_ns', 'bnd_ns', 'curv_ns', 'violation'])
    return dict(
        max_prop1_p_resid=max_prop1_p_resid,
        max_prop1_d_resid=max_prop1_d_resid,
        max_lp_eig=max_lp_eig,
        max_ld_eig=max_ld_eig,
        prop2_checks=prop2_checks,
        prop2_violations=prop2_violations,
        prop3_checks=prop3_checks,
        prop3_violations=prop3_violations,
        thm2_df=df_t2,
    )


def verify_thm1_and_prop3():
    """Verify Theorem 2 with nonzero curvature forcing + finite reset, and empirical Proposition 3."""
    rng = np.random.default_rng(20261203)
    n = 12
    K = 360
    alpha = 0.8
    ij = np.array(np.triu_indices(n, 1))
    e = np.zeros(n)
    delta = np.zeros(n)
    e[0] = 20.0; e -= e.mean()
    delta[0] = 0.5; delta -= delta.mean()
    M_p, M_d, M_c = 0.05, 0.01, 0.005  # explicit nonzero bounded curvature!
    Lp_list, Ld_list = [], []
    e_hist, d_hist = [], []
    for k in range(K):
        mask = np.zeros(ij.shape[1], dtype=bool)
        if k % 2 == 0:
            mask[(ij[1] - ij[0]) == 1] = True
            mask[(ij[0] == 0) & (ij[1] == n - 1)] = True
        else:
            mask[(ij[1] - ij[0]) == 2] = True
        wp = weights(mask.astype(float), ij, n)
        wd = weights(0.6 * mask.astype(float), ij, n)
        Lp = laplacian(wp, ij, n)
        Ld = laplacian(wd, ij, n)
        Ap = np.eye(n) - alpha * Lp
        Ad = np.eye(n) - alpha * Ld
        Lp_list.append(Ap)
        Ld_list.append(Ad)
        c_prev = rng.normal(0, 1, n); c_prev -= c_prev.mean(); c_prev *= M_c / max(np.linalg.norm(c_prev), 1e-12)
        eta_p = rng.normal(0, 1, n); eta_p -= eta_p.mean(); eta_p *= M_p / max(np.linalg.norm(eta_p), 1e-12)
        eta_d = rng.normal(0, 1, n); eta_d -= eta_d.mean(); eta_d *= M_d / max(np.linalg.norm(eta_d), 1e-12)
        # Finite reset at k = 40 before final tracking horizon k > 40
        if k == 40:
            e = e * 0.2
            delta = delta * 0.2
        e = Ap @ (e + delta - c_prev) + eta_p
        delta = Ad @ (delta - c_prev) + eta_d
        e_hist.append(float(np.linalg.norm(e)))
        d_hist.append(float(np.linalg.norm(delta)))

    Pi = np.eye(n) - np.ones((n, n)) / n
    omega_p = float(np.linalg.norm(Pi @ Lp_list[1] @ Lp_list[0] @ Pi, ord=2)) ** 0.5
    omega_d = float(np.linalg.norm(Pi @ Ld_list[1] @ Ld_list[0] @ Pi, ord=2)) ** 0.5
    Gamma_p, Gamma_d = 1.0, 1.0
    for s in range(0, 10):
        Pp = Pi.copy(); Pd = Pi.copy()
        for k_step in range(s, 30):
            Gamma_p = max(Gamma_p, float(np.linalg.norm(Pp, ord=2)) / (omega_p ** (k_step - s)))
            Gamma_d = max(Gamma_d, float(np.linalg.norm(Pd, ord=2)) / (omega_d ** (k_step - s)))
            Pp = Lp_list[k_step % 2] @ Pp
            Pd = Ld_list[k_step % 2] @ Pd
    bound_delta = Gamma_d * (M_d + M_c) / (1.0 - omega_d)
    bound_e = (Gamma_p / (1.0 - omega_p)) * (M_p + M_c + bound_delta)
    print(f'[Thm 2] Finite-reset + nonzero curvature M_c={M_c}: omega_p={omega_p:.4f}, Gamma_p={Gamma_p:.4f}, omega_d={omega_d:.4f}, Gamma_d={Gamma_d:.4f}')
    print(f'        Tail norm delta={max(d_hist[-20:]):.4e} <= bound={bound_delta:.4e}')
    print(f'        Tail norm e    ={max(e_hist[-20:]):.4e} <= bound={bound_e:.4e}')
    assert max(d_hist[-20:]) <= bound_delta + 1e-12
    assert max(e_hist[-20:]) <= bound_e + 1e-12

    # Empirical Proposition 3 MC: 3/5 equal-weight correlated-drift stress vs unbiased peers (empirical robustness check, not a universal breakdown theorem)
    trials = 200
    clean_errs, adv_errs = [], []
    true_d = 0.35
    for _ in range(trials):
        t0, t1, t2 = 0, 1, 2
        c_clean = [float(_weighted_huber_center(rng.normal(true_d * t, 0.08, 5), np.ones(5), scale=0.17, kappa=2.5)) for t in (t0, t1, t2)]
        clean_errs.append(abs((c_clean[2] - c_clean[0]) / (t2 - t0) - true_d))
        b_adv = np.array([0.0, 0.0, 0.4, 0.4, 0.4])
        c_adv = [float(_weighted_huber_center(rng.normal((true_d - b_adv) * t, 0.08), np.ones(5), scale=0.17, kappa=2.5)) for t in (t0, t1, t2)]
        adv_errs.append(abs((c_adv[2] - c_adv[0]) / (t2 - t0) - true_d))
    print(f'[Prop 3 Empirical MC] Unbiased mean={np.mean(clean_errs):.4f}, 3/5 equal-weight correlated-drift MC mean={np.mean(adv_errs):.4f}')
    assert np.mean(clean_errs) < 0.06 and np.mean(adv_errs) > 4.0 * np.mean(clean_errs)

    return dict(
        M_c=M_c, M_p=M_p, M_d=M_d, omega_p=omega_p, Gamma_p=Gamma_p, omega_d=omega_d, Gamma_d=Gamma_d,
        thm1_tail_delta=max(d_hist[-20:]), thm1_bound_delta=bound_delta,
        thm1_tail_e=max(e_hist[-20:]), thm1_bound_e=bound_e,
        prop3_clean_err=float(np.mean(clean_errs)), prop3_adv_err=float(np.mean(adv_errs)),
    )


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    proto = json.loads((PUB / 'configs/dynamic_development_protocol.json').read_text(encoding='utf-8'))
    cfg = proto['base_configuration']
    scale = float(cfg['public_protocol']['reference_ns'])

    cases = [
        ('code_development', '20250710', 'galileo', 'normal', 'T0_geometry', 'bdsr'),
        ('code_development', '20250710', 'galileo', 'clock_jump', 'T0_geometry', 'bdsr'),
        ('code_development', '20250710', 'galileo', 'storm_100', 'T0_geometry', 'bdsr'),
        ('code_development', '20250724', 'gps', 'storm_100', 'T1_cap4', 'bdsr'),
        ('code_validation', '20250910', 'galileo', 'normal', 'T0_geometry', 'bdsr'),
        ('code_validation', '20250924', 'bds3', 'clock_jump', 'T1_cap4', 'bdsr'),
        ('code_development', '20250710', 'galileo', 'clock_jump', 'T1_cap1', 'bdsr_async'),
        ('code_development', '20250724', 'galileo', 'clock_jump', 'T1_cap1', 'bdsr_async'),
        ('code_validation', '20250910', 'gps', 'clock_jump', 'T1_cap1', 'bdsr_async'),
        ('code_development', '20250710', 'gps', 'storm_100', 'T2_cap4', 'bdsr_async'),
        ('code_validation', '20250924', 'bds3', 'clock_jump', 'T2_cap4', 'bdsr_async'),
    ]
    rows = []
    all_t2 = []
    for folder, day, sys_name, sc_name, net_name, m_name in cases:
        prod_path = PROC / f'{folder}/{day}_{sys_name}.npz'
        with np.load(prod_path, allow_pickle=False) as f:
            product = {k: f[k] for k in ('x', 'time_s', 'positions_km', 'satellites')}
        sc = next(s for s in proto['scenarios'] if s['name'] == sc_name)
        sys_code = {'gps': 1, 'galileo': 2, 'bds3': 3}[sys_name]
        seed_day = int(day) * 10 + sys_code
        raw = make_raw(cfg, seed_day, sc, 0, product)
        pairs, visible, distance = topology(product['positions_km'], cfg['public_protocol']['neighbors'], 6371.0)
        rng = np.random.default_rng(np.random.SeedSequence([cfg['experiment_seed'], seed_day, 0, 260]))
        deliv = simulate_delivery(pairs, raw['x'].shape[1], raw['time_s'], visible, distance,
                                  raw['available'], raw['z'], raw['sigma'], proto['modes'][net_name], rng.random(visible.shape))
        obs = dict(ij=pairs, time_s=raw['time_s'], available=deliv['available'],
                   z=deliv['z'] / scale, sigma=deliv['sigma'] / scale,
                   geom=np.zeros_like(deliv['sigma']), hw=np.zeros_like(deliv['sigma']))
        tr = run_bdsr_with_theory_trace(obs, cfg, raw['x'], raw['beta'], method=m_name)
        t2df = tr['thm2_df']
        if len(t2df):
            all_t2.append(t2df)
        t2_cnt = int(len(t2df))
        t2_viol = int(t2df['violation'].sum()) if t2_cnt else 0
        t2_max_rat = float((t2df['emp_ns'] / np.maximum(t2df['bnd_ns'], 1e-12)).max()) if t2_cnt else 0.0
        print(f"[Real {day} {sys_name:7s} {sc_name:10s} {net_name:11s}] "
              f"Prop1=({tr['max_prop1_p_resid']:.2e},{tr['max_prop1_d_resid']:.2e}) | "
              f"Prop2={tr['prop2_violations']}/{tr['prop2_checks']} | "
              f"Prop3={tr['prop3_violations']}/{tr['prop3_checks']} | "
              f"Thm3(actual_algo)={t2_viol}/{t2_cnt} (ratio={t2_max_rat:.4f})")
        assert tr['max_prop1_p_resid'] < 1e-10
        assert tr['max_prop1_d_resid'] < 1e-10
        assert tr['max_lp_eig'] < 2.0 and tr['max_ld_eig'] < 2.0
        assert tr['prop2_violations'] == 0
        assert tr['prop3_violations'] == 0
        assert t2_viol == 0
        rows.append(dict(
            date=day, system=sys_name, scenario=sc_name, network=net_name, method=m_name,
            prop1_phase_resid=tr['max_prop1_p_resid'],
            prop1_drift_resid=tr['max_prop1_d_resid'],
            max_lp_eig=tr['max_lp_eig'],
            max_ld_eig=tr['max_ld_eig'],
            prop2_checks=tr['prop2_checks'],
            prop2_violations=tr['prop2_violations'],
            prop3_checks=tr['prop3_checks'],
            prop3_violations=tr['prop3_violations'],
            thm2_checks=t2_cnt,
            thm2_violations=t2_viol,
            thm2_max_ratio=t2_max_rat,
        ))

    thm1_prop3 = verify_thm1_and_prop3()
    df_all_t2 = pd.concat(all_t2, ignore_index=True) if all_t2 else pd.DataFrame()
    thm1_prop3['thm2_actual_algo_checks'] = int(len(df_all_t2))
    thm1_prop3['thm2_actual_algo_violations'] = int(df_all_t2['violation'].sum()) if len(df_all_t2) else 0
    pd.DataFrame(rows).to_csv(OUT_DIR / 'phase2_theory_verification.csv', index=False)
    (OUT_DIR / 'phase2_synthetic_checks.json').write_text(json.dumps(thm1_prop3, indent=2), encoding='utf-8')
    print(f"ARCHIVED_CASES_REPLAYED (actual_algo_thm3={thm1_prop3['thm2_actual_algo_violations']}/{thm1_prop3['thm2_actual_algo_checks']})")
