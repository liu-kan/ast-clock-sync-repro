"""Rebuild the 2025 within-record switching study and substitute RDIF at the same switch epochs.
Adapted from the project archive run_switching_regime_study.py. The original 61 arms use
the stable cache tie convention including the handoff replica. The seven new cells use
the frozen RDIF settings and the unchanged selection mask. No future data enter the mask.
"""
import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd

from service import PKG as PUB, PROC, DIR
from src.network_model import weights
from link_scheduler import LinkScheduler
from dynamic_link_transport import DeliveryQueue, Packet
from product_observations import topology
from formal_study import construct_observations, SYSTEMS, DESIGN
from constructive_observers import _run_core, _run_edge_memory_track, _weighted_huber_center, LOCKED_CONFIG
from external_sota_observers import run as sota_run, LOCKED_SOTA_CONFIG
from aerospace_metrics_helper import compute_aerospace_metrics

_G = {}


def _init_w():
    proto = json.loads((PUB / 'configs/dynamic_development_protocol.json').read_text(encoding='utf-8'))
    design = json.loads(DESIGN.read_text(encoding='utf-8'))
    _G['proto'] = proto
    _G['cfg'] = proto['base_configuration']
    _G['design'] = design
    _G['scale'] = float(_G['cfg']['public_protocol']['reference_ns'])


def _simulate_piecewise_delivery(pairs, n_nodes, times, visible, distance, available, z, sigma,
                                 modes_map, mode_schedule, delay_uniform):
    """Exact causal piecewise version of ``simulate_delivery`` allowing mid-record regime transitions."""
    K, m = visible.shape
    dt = float(times[1] - times[0])
    out_avail = np.zeros((K, m), dtype=bool)
    out_z = np.zeros((K, m), dtype=float)
    out_sig = np.zeros((K, m), dtype=float)

    prev_mode_name = None
    scheduler = None
    queue = DeliveryQueue(3 * dt)
    active = np.zeros(m, dtype=bool)
    tenure = np.zeros(m, dtype=np.int32)
    previous = np.zeros(m, dtype=bool)
    seg_start = 0

    for k, now in enumerate(times):
        mname = mode_schedule[k]
        mode = modes_map[mname]
        if mname != prev_mode_name:
            cap = mode['capacity']
            scheduler = LinkScheduler(pairs, n_nodes, cap) if cap is not None else None
            queue.max_age_s = float(mode['max_age_epochs']) * dt
            seg_start = k
            prev_mode_name = mname

        hold = int(mode['hold_epochs'])
        acq = int(mode['acquisition_epochs'])
        delays = np.asarray(mode['delay_epochs'])
        cdf = np.cumsum(np.asarray(mode['delay_probabilities'], dtype=float))
        cdf[-1] = 1.0

        if scheduler is None:
            active = visible[k].copy()
        elif (k - seg_start) % hold == 0:
            active = scheduler.step(visible[k], distance[k])
        else:
            active = active & visible[k]

        tenure = np.where(active, np.where(previous, tenure + 1, 1), 0)
        previous = active.copy()
        allow = active & (tenure > acq) & available[k]

        emitted = []
        for e in np.flatnonzero(allow):
            d_steps = int(delays[np.searchsorted(cdf, float(delay_uniform[k, e]), side='right')])
            emitted.append(Packet(int(e), float(now), float(now + d_steps * dt), float(z[k, e]), float(sigma[k, e])))
        delivered, _ = queue.step(float(now), emitted)
        for pkt in delivered:
            if pkt.source_s == float(now):
                out_avail[k, pkt.edge] = True
                out_z[k, pkt.edge] = pkt.value
                out_sig[k, pkt.edge] = pkt.sigma
    return dict(available=out_avail, z=out_z, sigma=out_sig)


AGE_UNKNOWN_OR_EXPIRED = 255  # 0xFF sentinel: origin unknown (t < 0) or age >= 255 epochs


def encode_lww_message(k: int, F_row: np.ndarray, T_row: np.ndarray):
    """Encode node u's local LWW vector (F_row, T_row) at epoch k into fixed-width wire packet.

    Format (for n <= 32):
      - bitmask: uint32 (4 bytes) packing F_row[0..n-1]
      - ages_u8: uint8[n] (n bytes):
          * 0..254 (= k - T_row[w]) for valid known origins with age <= 254 epochs
          * 255 (0xFF = AGE_UNKNOWN_OR_EXPIRED) whenever T_row[w] < 0 or (k - T_row[w]) >= 255
    Total directed message size: 4 + n bytes (36 B for n = 32; 72 B bidirectional per undirected link-epoch).
    Returns (bitmask_u32, ages_u8, unknown_cnt, expired_cnt, finite_max_age).
    """
    n = len(T_row)
    if n > 32:
        raise ValueError(f'uint32 bitmask supports n <= 32, got n={n}')
    bitmask = 0
    ages_u8 = np.full(n, AGE_UNKNOWN_OR_EXPIRED, dtype=np.uint8)
    unknown_cnt = 0
    expired_cnt = 0
    finite_max = -1
    for w in range(n):
        if int(F_row[w]):
            bitmask |= (1 << w)
        tw = int(T_row[w])
        if tw < 0:
            unknown_cnt += 1
        else:
            age = int(k) - tw
            if age >= AGE_UNKNOWN_OR_EXPIRED:
                expired_cnt += 1
            else:
                ages_u8[w] = age
                if age > finite_max:
                    finite_max = age
    return np.uint32(bitmask), ages_u8, unknown_cnt, expired_cnt, finite_max


def decode_and_merge_lww_message(k: int, bitmask: np.uint32, ages_u8: np.ndarray,
                                 F_dst: np.ndarray, T_dst: np.ndarray):
    """Decode wire packet (bitmask, ages_u8) at epoch k and merge in-place into (F_dst, T_dst).

    Origins with ages_u8[w] == 255 (AGE_UNKNOWN_OR_EXPIRED) are strictly skipped so unknown or
    expired entries never reconstruct a spurious newer timestamp and never overwrite local state.
    """
    bm = int(bitmask)
    for w in range(len(ages_u8)):
        age = int(ages_u8[w])
        if age == AGE_UNKNOWN_OR_EXPIRED:
            continue
        t_rec = int(k) - age
        if t_rec > int(T_dst[w]):
            T_dst[w] = t_rec
            F_dst[w] = (bm >> w) & 1


def _run_distributed_lww_bitset_quorum(obs_norm, cfg, q_ema_global, warmup=30, thr=0.50):
    """Genuine node-level Latest-Write-Wins (LWW) Bit-Vector Quorum Dissemination over active links.

    Uses causal per-epoch snapshots + wire-level `uint8`-sentinel age encoding (`encode_lww_message` /
    `decode_and_merge_lww_message`, sentinel `0xFF` = unknown/expired). Per directed message payload
    for n <= 32 is 4 + n bytes (28..36 B/dir; 56..72 B total bidirectional per active undirected link-epoch).
    Exact uint16-timestamp alternative requires 4 + 2n bytes/dir (max 68 B/dir, 136 B bidir).
    """
    ij = np.asarray(obs_norm['ij'], dtype=int)
    i, j = ij
    n = int(ij.max() + 1)
    K = len(obs_norm['time_s'])
    avail = np.asarray(obs_norm['available'], dtype=bool)
    min_neighbors = int(cfg['algorithm']['min_vote_neighbors'])

    T = np.full((n, n), -1, dtype=np.int32)
    F = np.ones((n, n), dtype=np.int8)
    prevk = np.full(len(i), -10000, dtype=np.int32)
    q_bar = np.ones(n, dtype=float)

    q_inst_global = np.zeros(K, dtype=float)
    q_hat_nodes = np.zeros((K, n), dtype=float)
    q_bar_nodes = np.zeros((K, n), dtype=float)
    s_nodes = np.zeros((K, n), dtype=bool)

    max_finite_age = 0
    expired_tx_count = 0
    unknown_tx_count = 0

    idx_n = np.arange(n)
    for k in range(K):
        a = avail[k]
        gap = k - prevk
        short_now = a & (gap > 0) & (gap <= 2)
        deg_short = np.bincount(i[short_now], minlength=n) + np.bincount(j[short_now], minlength=n)
        local_ok = (deg_short >= min_neighbors).astype(np.int8)
        q_inst_global[k] = float(local_ok.mean())

        # Step 1: self update
        T[idx_n, idx_n] = k
        F[idx_n, idx_n] = local_ok

        # Step 2: causal per-epoch snapshot LWW merge via wire codec (zero intra-epoch multi-hop)
        if np.any(a):
            T_prev = T.copy()
            F_prev = F.copy()
            act = np.flatnonzero(a)
            ui, uj = i[act], j[act]
            pkts = {}
            for s_nd in np.unique(np.concatenate([ui, uj])):
                bm, ages_u8, uk, ex, fmax = encode_lww_message(k, F_prev[s_nd], T_prev[s_nd])
                pkts[int(s_nd)] = (bm, ages_u8)
                unknown_tx_count += uk
                expired_tx_count += ex
                if fmax > max_finite_age:
                    max_finite_age = fmax
            for s_vec, d_vec in ((uj, ui), (ui, uj)):
                for s_nd, d_nd in zip(s_vec, d_vec):
                    bm, ages_u8 = pkts[int(s_nd)]
                    decode_and_merge_lww_message(k, bm, ages_u8, F[d_nd], T[d_nd])
            prevk[a] = k

        # Step 3: local quorum fraction, local EMA, local switch flag
        q_hat = F.mean(axis=1)
        q_bar = 0.9 * q_bar + 0.1 * q_hat
        q_hat_nodes[k] = q_hat
        q_bar_nodes[k] = q_bar
        s_nodes[k] = (k >= warmup) & (q_bar < thr)

    return dict(
        q_inst_global=q_inst_global,
        q_hat_nodes=q_hat_nodes,
        q_bar_nodes=q_bar_nodes,
        s_nodes=s_nodes,
        payload_per_dir_bytes=4 + n,
        payload_bidir_bytes=2 * (4 + n),
        payload_u16_per_dir_bytes=4 + 2 * n,
        max_finite_age_epochs=int(max_finite_age),
        expired_tx_count=int(expired_tx_count),
        unknown_tx_count=int(unknown_tx_count),
    )


def _run_track_a_step(k, a_k, z_k, sig_k, geom_k, hw_k, ij, inc_edges, inc_other, inc_sign,
                      cfg, spec, st):
    """Execute one exact epoch step of BDSR-Async (Track A) updating state dict `st` in place."""
    i, j = ij
    n = st['n']
    m = len(i)
    ac = cfg['algorithm']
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
    async_window = int(spec['async_window'])
    async_drift_prop_sd = float(spec['async_drift_prop_sd'])
    precision_weighted = bool(spec['precision_weighted_center'])

    scale_floor_sq = scale_floor * scale_floor
    drift_floor_sq = drift_scale_floor * drift_scale_floor
    conf_floor = 0.5 * scale_floor_sq
    conf_d_floor = 0.5 * drift_floor_sq

    predicted = st['hat'].copy()
    predicted[:, 0] += predicted[:, 1]

    z = np.zeros(m, dtype=float)
    budget = np.zeros(m, dtype=float)
    if np.any(a_k):
        z[a_k] = z_k[a_k]
        budget[a_k] = sig_k[a_k] ** 2 + geom_k[a_k] ** 2 + hw_k[a_k] ** 2

    gap = k - st['prevk']
    valid = a_k & (gap > 0) & (gap <= max_gap)
    y = np.zeros((m, 2), dtype=float)
    y[:, 0] = z
    if np.any(valid):
        y[valid, 1] = (z[valid] - st['prev'][valid]) / gap[valid]
    residual = y - (predicted[i] - predicted[j])

    short_now = valid & (gap <= 2)
    change_now = (z - st['prev']) - (predicted[i, 1] - predicted[j, 1]) * gap
    thr_now = np.maximum(jump_thr, noise_mult * np.sqrt(budget + st['prev_variance']))
    pos_now = short_now & (change_now > thr_now)
    neg_now = short_now & (change_now < -thr_now)

    if async_window > 0 and np.any(a_k):
        short_async = valid & (gap <= max_gap)
        thr_async = np.maximum(
            jump_thr,
            noise_mult * np.sqrt(budget + st['prev_variance'] + (async_drift_prop_sd * np.maximum(gap - 1, 0)) ** 2),
        )
        pos_async = short_async & (change_now > thr_async)
        neg_async = short_async & (change_now < -thr_async)
        st['buf_k'][a_k] = k
        st['buf_z'][a_k] = z[a_k]
        st['buf_var'][a_k] = budget[a_k]
        st['buf_pred_i0'][a_k] = predicted[i[a_k], 0]
        st['buf_pred_j0'][a_k] = predicted[j[a_k], 0]
        st['buf_pred_i1'][a_k] = predicted[i[a_k], 1]
        st['buf_pred_j1'][a_k] = predicted[j[a_k], 1]
        st['buf_change_sign'][a_k] = 0
        st['buf_change_sign'][pos_async] = 1
        st['buf_change_sign'][neg_async] = -1

    if k >= acq_steps:
        counts = np.bincount(i[short_now], minlength=n) + np.bincount(j[short_now], minlength=n)
        posvotes = np.bincount(i[pos_now], minlength=n) + np.bincount(j[neg_now], minlength=n)
        negvotes = np.bincount(i[neg_now], minlength=n) + np.bincount(j[pos_now], minlength=n)
        votes = np.maximum(posvotes, negvotes)
        detected = (
            (votes >= min_neighbors)
            & (votes >= vote_frac * np.maximum(counts, 1))
            & ~st['quarantined']
            & (st['probation'] == 0)
        )
        for node in np.flatnonzero(detected):
            es = inc_edges[node]
            es = es[short_now[es]]
            other = np.where(i[es] == node, j[es], i[es])
            es = es[~st['quarantined'][other]]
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

        if async_window > 0 and np.any(a_k):
            active_nodes = np.unique(ij[:, a_k].ravel())
            for node in active_nodes:
                if st['quarantined'][node] or st['probation'][node] > 0 or detected[node]:
                    continue
                if counts[node] >= min_neighbors:
                    continue
                es = inc_edges[node]
                other = inc_other[node]
                sign = inc_sign[node]
                age = k - st['buf_k'][es]
                fresh_buf = (
                    (age >= 0) & (age < async_window)
                    & (st['buf_k'][es] > st['node_last_reset_k'][node])
                    & (st['buf_k'][es] > st['node_last_reset_k'][other])
                    & ~st['quarantined'][other]
                )
                if fresh_buf.sum() < min_neighbors:
                    continue
                es_b = es[fresh_buf]
                sign_b = sign[fresh_buf]
                age_b = age[fresh_buf]
                ks_b = st['buf_k'][es_b]
                order = np.argsort(-ks_b, kind='stable')
                es_b, sign_b, age_b, ks_b = es_b[order], sign_b[order], age_b[order], ks_b[order]
                evote = sign_b * st['buf_change_sign'][es_b]
                if evote[0] == 0:
                    continue
                dir0 = int(np.sign(evote[0]))
                sub_es = es_b[:min_neighbors]
                sub_sign = sign_b[:min_neighbors]
                sub_age = age_b[:min_neighbors]
                sub_ks = ks_b[:min_neighbors]
                if np.sum(evote[:min_neighbors] == dir0) < min_neighbors:
                    continue
                oldest_e = sub_es[-1]
                d_ref = float(st['buf_pred_i1'][oldest_e] if i[oldest_e] == node else st['buf_pred_j1'][oldest_e])
                pred_other_ke = np.where(i[sub_es] == node, st['buf_pred_j0'][sub_es], st['buf_pred_i0'][sub_es])
                implied_phi_k = pred_other_ke + sub_sign * st['buf_z'][sub_es] + d_ref * sub_age
                offset_b = implied_phi_k - predicted[node, 0]
                unc_b = np.sqrt(st['buf_var'][sub_es] + (async_drift_prop_sd * sub_age) ** 2)
                center_b = _weighted_huber_center(offset_b, 1.0 / (1.0 + unc_b * unc_b), scale_floor, kappa) if precision_weighted else float(np.median(offset_b))
                comp_b = np.abs(offset_b - center_b) <= np.maximum(scale_floor, 3.0 * unc_b)
                phase_thr_b = max(jump_thr, 3.0 * float(np.median(unc_b)))
                if dir0 * center_b > phase_thr_b and comp_b.sum() >= min_neighbors:
                    detected[node] = True
                    st['node_jump_start_k'][node] = int(sub_ks.min())
                    st['node_pre_jump_d'][node] = d_ref

        st['quarantined'] |= detected
        st['streak'][detected] = 0
        st['node_det_k'][detected] = k

    quarantine_snapshot = st['quarantined'].copy()
    ready = np.zeros(n, dtype=bool)
    centers = np.zeros(n, dtype=float)
    drift_candidates = np.full(n, np.nan, dtype=float)

    for node in np.flatnonzero(quarantine_snapshot):
        es = inc_edges[node]
        other = inc_other[node]
        sign = inc_sign[node]
        sync_mask = valid[es] & ~quarantine_snapshot[other]
        if sync_mask.sum() >= min_neighbors:
            es_u = es[sync_mask]
            other_u = other[sync_mask]
            sign_u = sign[sync_mask]
            cands = predicted[other_u, 0] + sign_u * z[es_u]
            inv_v = (1.0 / (1.0 + budget[es_u])) if precision_weighted else None
            centers[node] = _weighted_huber_center(cands, inv_v, scale_floor, kappa)
            if st['streak'][node] < st['q_center_hist'].shape[1]:
                st['q_center_hist'][node, st['streak'][node]] = centers[node]
                st['q_epoch_hist'][node, st['streak'][node]] = k
            else:
                st['q_center_hist'][node, :-1] = st['q_center_hist'][node, 1:]
                st['q_epoch_hist'][node, :-1] = st['q_epoch_hist'][node, 1:]
                st['q_center_hist'][node, -1] = centers[node]
                st['q_epoch_hist'][node, -1] = k
            st['streak'][node] += 1
            if st['streak'][node] >= needed:
                ready[node] = True
                if needed >= 3:
                    c0, c1, c2 = st['q_center_hist'][node, 0], st['q_center_hist'][node, 1], st['q_center_hist'][node, 2]
                    t0, t1, t2 = st['q_epoch_hist'][node, 0], st['q_epoch_hist'][node, 1], st['q_epoch_hist'][node, 2]
                    if t2 > t1 > t0:
                        d01 = (c1 - c0) / (t1 - t0)
                        d12 = (c2 - c1) / (t2 - t1)
                        d02 = (c2 - c0) / (t2 - t0)
                        if abs(d12 - d01) <= slope_tol:
                            drift_candidates[node] = d02
        elif async_window > 0:
            age = k - st['buf_k'][es]
            start_k = max(st['node_jump_start_k'][node], st['node_det_k'][node] - async_window + 1)
            post_mask = (st['buf_k'][es] >= start_k) & (age >= 0) & (age <= max(async_window, 8)) & ~quarantine_snapshot[other]
            has_post_det = np.any(post_mask & (st['buf_k'][es] > st['node_det_k'][node]))
            if post_mask.sum() >= min_neighbors and has_post_det:
                es_u = es[post_mask]
                sign_u = sign[post_mask]
                age_u = age[post_mask]
                d_ref = st['node_pre_jump_d'][node]
                pred_other_ke = np.where(i[es_u] == node, st['buf_pred_j0'][es_u], st['buf_pred_i0'][es_u])
                cands = pred_other_ke + sign_u * st['buf_z'][es_u] + d_ref * age_u
                unc_u = np.sqrt(st['buf_var'][es_u] + (async_drift_prop_sd * age_u) ** 2)
                centers[node] = _weighted_huber_center(cands, 1.0 / (1.0 + unc_u * unc_u), scale_floor, kappa)
                drift_candidates[node] = d_ref
                ready[node] = True
            elif k - st['node_det_k'][node] > max(async_window + 4, 10):
                st['quarantined'][node] = False
                st['streak'][node] = 0
        else:
            st['streak'][node] = 0

    gap_pos = np.maximum(gap, 1)
    gap_sq = gap_pos * gap_pos
    variance = budget * (1.0 + 2.0 / gap_sq) * 0.5
    predscale = np.maximum(st['confidence'][i] + st['confidence'][j], scale_floor_sq)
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
        var_d = (budget[admitted_now] + st['prev_variance'][admitted_now]) / gap_sq[admitted_now]
        predscale_d = np.maximum(st['confidence_d'][i[admitted_now]] + st['confidence_d'][j[admitted_now]], drift_floor_sq)
        t_d = np.abs(r_adm[:, 1]) / np.sqrt(var_d + predscale_d)
        g_drift[admitted_now] = np.minimum(1.0, kappa / np.maximum(np.maximum(t_d, t_p), 1e-12))

    ramp = np.minimum(1.0 - st['probation'][i] / (prob_steps + 1), 1.0 - st['probation'][j] / (prob_steps + 1))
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
    if np.any(ready):
        hat[ready, 0] = centers[ready]
        hat[ready, 1] = predicted[ready, 1]
        for node in np.flatnonzero(ready):
            dc = drift_candidates[node]
            if np.isfinite(dc):
                if (async_window > 0 and st['streak'][node] < needed) or abs(dc - predicted[node, 1]) > drift_gate:
                    hat[node, 1] = dc
        st['quarantined'][ready] = False
        st['node_last_reset_k'][ready] = k

    st['hat'] = hat
    st['confidence'] = np.maximum(conf_floor, 0.9 * st['confidence'] + 0.1 * np.sum(update * update, axis=1))
    st['confidence_d'] = np.maximum(conf_d_floor, 0.9 * st['confidence_d'] + 0.1 * (update[:, 1] * update[:, 1]))
    st['prevk'][reset_edge] = -10000
    if np.any(a_k):
        st['prev'][a_k] = z[a_k]
        st['prev_variance'][a_k] = budget[a_k]
        st['prevk'][a_k] = k
    st['probation'] = np.maximum(st['probation'] - 1, 0)
    st['probation'][ready] = prob_steps
    st['streak'][ready] = 0
    return hat


def _init_track_a_state(n, m, needed):
    return dict(
        n=n,
        hat=np.zeros((n, 2), dtype=float),
        prev=np.zeros(m, dtype=float),
        prev_variance=np.zeros(m, dtype=float),
        prevk=np.full(m, -10000, dtype=int),
        quarantined=np.zeros(n, dtype=bool),
        streak=np.zeros(n, dtype=int),
        probation=np.zeros(n, dtype=int),
        confidence=np.full(n, 400.0, dtype=float),
        confidence_d=np.full(n, 400.0, dtype=float),
        q_center_hist=np.zeros((n, max(needed, 2)), dtype=float),
        q_epoch_hist=np.full((n, max(needed, 2)), -10000, dtype=int),
        buf_k=np.full(m, -10000, dtype=int),
        buf_z=np.zeros(m, dtype=float),
        buf_var=np.zeros(m, dtype=float),
        buf_pred_i0=np.zeros(m, dtype=float),
        buf_pred_j0=np.zeros(m, dtype=float),
        buf_pred_i1=np.zeros(m, dtype=float),
        buf_pred_j1=np.zeros(m, dtype=float),
        buf_change_sign=np.zeros(m, dtype=np.int8),
        node_last_reset_k=np.full(n, -10000, dtype=int),
        node_det_k=np.full(n, -10000, dtype=int),
        node_jump_start_k=np.full(n, -10000, dtype=int),
        node_pre_jump_d=np.zeros(n, dtype=float),
    )


def _run_bumpless_handoff(obs_norm, cfg, est_st_norm, q_trace, scale,
                          warmup=30, lo=0.45, hi=0.55, blend_len=5, blend_cap_ns=20.0):
    """Causal bumpless-transfer switching between Track A (BDSR-Async) and Track B (Student-t).

    - Mem -> BDSR handoff: initializes Track A state (hat) directly from Track B's centered phase & drift,
      resets confidence floors to nominal uncertainty, and clears quarantine/stale difference history before step k.
    - BDSR -> Mem handoff: applies an L-step causal blend on centered state if Track A & B disagreement <= 20 ns,
      or immediate switch if Track A drifted > 20 ns during sparse warmup.
    """
    ij = np.asarray(obs_norm['ij'], dtype=int)
    i, j = ij
    n = int(ij.max() + 1)
    K, m = len(obs_norm['time_s']), len(i)
    spec = LOCKED_CONFIG['bdsr_async']
    ac = cfg['algorithm']
    needed = int(ac['quarantine_steps'])
    scale_floor = float(ac['scale_floor_ns'])
    drift_floor = float(spec['drift_scale_floor_ratio']) * scale_floor
    inc_edges = [np.flatnonzero((i == u) | (j == u)) for u in range(n)]
    inc_other = [np.where(i[es] == u, j[es], i[es]) for u, es in enumerate(inc_edges)]
    inc_sign = [np.where(i[es] == u, 1.0, -1.0) for u, es in enumerate(inc_edges)]

    st = _init_track_a_state(n, m, needed)
    avail_all = np.asarray(obs_norm['available'], dtype=bool)
    z_all = np.asarray(obs_norm['z'], dtype=float)
    sig_all = np.asarray(obs_norm['sigma'], dtype=float)
    geom_all = np.asarray(obs_norm['geom'], dtype=float)
    hw_all = np.asarray(obs_norm['hw'], dtype=float)

    use_mem = np.zeros(K, dtype=bool)
    out = np.zeros((K, n, 2), dtype=float)
    track_a_traj = np.zeros((K, n, 2), dtype=float)

    cur_mem = False
    blend_rem = 0
    blend_tot = 0

    for k in range(K):
        prev_mem = cur_mem
        if k >= warmup:
            if not cur_mem and q_trace[k] < lo:
                cur_mem = True
            elif cur_mem and q_trace[k] >= hi:
                cur_mem = False
        use_mem[k] = cur_mem

        if prev_mem and not cur_mem and k > 0:
            # Causal Track B -> Track A handoff using strictly centered (k-1) Track B state
            b_prev = est_st_norm[k - 1] - est_st_norm[k - 1].mean(axis=0, keepdims=True)
            st['hat'] = b_prev.copy()
            st['quarantined'][:] = False
            st['streak'][:] = 0
            st['probation'][:] = 0
            st['confidence'][:] = scale_floor * scale_floor
            st['confidence_d'][:] = drift_floor * drift_floor
            st['prevk'][:] = -10000
            st['buf_k'][:] = -10000
            st['node_last_reset_k'][:] = k - 1
            blend_rem = 0

        hat_a = _run_track_a_step(
            k, avail_all[k], z_all[k], sig_all[k], geom_all[k], hw_all[k],
            ij, inc_edges, inc_other, inc_sign, cfg, spec, st,
        )
        track_a_traj[k] = hat_a

        if not prev_mem and cur_mem:
            b_c = est_st_norm[k] - est_st_norm[k].mean(axis=0, keepdims=True)
            a_c = hat_a - hat_a.mean(axis=0, keepdims=True)
            disagree_ns = float(np.max(np.abs(b_c[:, 0] - a_c[:, 0])) * scale)
            if disagree_ns <= blend_cap_ns:
                blend_rem = blend_len
                blend_tot = blend_len
            else:
                blend_rem = 0

        if cur_mem:
            if blend_rem > 0:
                step_num = blend_tot - blend_rem + 1
                beta = float(step_num) / float(blend_tot)
                a_c = hat_a - hat_a.mean(axis=0, keepdims=True)
                b_c = est_st_norm[k] - est_st_norm[k].mean(axis=0, keepdims=True)
                out[k] = (1.0 - beta) * a_c + beta * b_c
                blend_rem -= 1
            else:
                out[k] = est_st_norm[k] - est_st_norm[k].mean(axis=0, keepdims=True)
        else:
            out[k] = hat_a - hat_a.mean(axis=0, keepdims=True)

    return out * scale, use_mem, track_a_traj * scale


def _log_transients(rows_sw, tr_name, sc_name, arm_name, date_str, sys_name, rep,
                    est_arm, mask_arm, est_a_ref, est_b_ref, x_true):
    K = est_arm.shape[0]
    sw_ks = np.flatnonzero(mask_arm[1:] != mask_arm[:-1]) + 1
    b_true = x_true[:, :, 0] - x_true[:, :, 0].mean(axis=1, keepdims=True)
    for k_sw in sw_ks:
        direction = 'BDSR_to_Mem' if mask_arm[k_sw] else 'Mem_to_BDSR'
        c_cur = est_arm[k_sw, :, 0] - est_arm[k_sw, :, 0].mean()
        c_prv = est_arm[k_sw - 1, :, 0] - est_arm[k_sw - 1, :, 0].mean()
        e_cur = c_cur - b_true[k_sw]
        e_prv = c_prv - b_true[k_sw - 1]

        a_c = est_a_ref[k_sw, :, 0] - est_a_ref[k_sw, :, 0].mean()
        b_c = est_b_ref[k_sw, :, 0] - est_b_ref[k_sw, :, 0].mean()
        d_cur = (est_arm[k_sw, :, 1] - est_arm[k_sw, :, 1].mean()) / 30.0
        d_prv = (est_arm[k_sw - 1, :, 1] - est_arm[k_sw - 1, :, 1].mean()) / 30.0
        gauge_gap = abs(float(est_b_ref[k_sw, :, 0].mean() - est_a_ref[k_sw, :, 0].mean()))
        e_post10 = est_arm[k_sw:min(K, k_sw + 10), :, 0] - x_true[k_sw:min(K, k_sw + 10), :, 0]
        e_post10 -= e_post10.mean(axis=1, keepdims=True)
        rows_sw.append(dict(
            transition=tr_name, scenario=sc_name, strategy=arm_name, date=date_str, system=sys_name, rep=rep,
            k_switch=int(k_sw), direction=direction,
            centered_err_jump_max_ns=float(np.max(np.abs(e_cur - e_prv))),
            track_disagreement_max_ns=float(np.max(np.abs(b_c - a_c))),
            centered_phase_step_max_ns=float(np.max(np.abs(c_cur - c_prv))),
            raw_phase_step_max_ns=float(np.max(np.abs(est_arm[k_sw, :, 0] - est_arm[k_sw - 1, :, 0]))),
            drift_jump_max_ps_s=float(1000.0 * np.max(np.abs(d_cur - d_prv))),
            gauge_offset_ns=gauge_gap,
            post10_rmse_ns=float(np.sqrt(np.mean(e_post10 ** 2))),
        ))


def _record_dist_audit(rows_dist, tr_name, sc_name, date_str, sys_name, rep,
                       q_ema_global, dist_out, use_dyn):
    q_inst_g = dist_out['q_inst_global']
    q_hat_n = dist_out['q_hat_nodes']
    q_bar_n = dist_out['q_bar_nodes']
    s_n = dist_out['s_nodes']

    inst_err = np.abs(q_hat_n - q_inst_g[:, None])
    ema_err = np.abs(q_bar_n - q_ema_global[:, None])
    unanimous = np.all(s_n, axis=1) | np.all(~s_n, axis=1)

    # Longest continuous split-decision streak
    split_flags = ~unanimous
    max_split, cur = 0, 0
    for f in split_flags:
        if f:
            cur += 1
            if cur > max_split:
                max_split = cur
        else:
            cur = 0

    # Measure dissemination lag around centralized transitions
    cent_sw = np.flatnonzero(use_dyn[1:] != use_dyn[:-1]) + 1
    first_lags, last_lags = [], []
    for k_c in cent_sw:
        target = bool(use_dyn[k_c])
        win = s_n[max(0, k_c - 5):min(len(use_dyn), k_c + 40)]
        match_frac = np.mean(win == target, axis=1)
        idx_first = np.flatnonzero(match_frac > 0)
        idx_last = np.flatnonzero(match_frac == 1.0)
        k_base = max(0, k_c - 5)
        if len(idx_first):
            first_lags.append(int(k_base + idx_first[0] - k_c))
        if len(idx_last):
            last_lags.append(int(k_base + idx_last[0] - k_c))

    rows_dist.append(dict(
        transition=tr_name, scenario=sc_name, date=date_str, system=sys_name, rep=rep,
        mean_abs_inst_q_err=float(np.mean(inst_err)),
        p95_abs_inst_q_err=float(np.quantile(inst_err, 0.95)),
        mean_abs_ema_q_err=float(np.mean(ema_err)),
        p95_abs_ema_q_err=float(np.quantile(ema_err, 0.95)),
        unanimous_pct=float(100.0 * np.mean(unanimous)),
        max_split_window_steps=int(max_split),
        first_node_lag_steps=float(np.mean(first_lags)) if first_lags else np.nan,
        last_node_lag_steps=float(np.mean(last_lags)) if last_lags else np.nan,
        payload_per_dir_bytes=int(dist_out['payload_per_dir_bytes']),
        payload_bidir_bytes=int(dist_out['payload_bidir_bytes']),
        max_finite_age_epochs=int(dist_out['max_finite_age_epochs']),
        expired_tx_count=int(dist_out['expired_tx_count']),
        unknown_tx_count=int(dist_out['unknown_tx_count']),
    ))


def _run_shard(task):
    date_str, sys_name = task
    proto = _G['proto']
    cfg = _G['cfg']
    design = _G['design']
    scale = _G['scale']
    day = date_str.replace('-', '')
    seed_day = int(day) * 10 + SYSTEMS[sys_name]

    with np.load(PROC / f'code_reserved/{day}_{sys_name}.npz', allow_pickle=False) as f:
        product = {k: f[k] for k in ('x', 'time_s', 'positions_km', 'satellites')}
    pairs, visible, distance = topology(product['positions_km'], cfg['public_protocol']['neighbors'], 6371.0)
    K = len(product['time_s'])

    transitions = {
        'T0_to_T2_cap1': ['T0_geometry'] * 160 + ['T2_cap1'] * (K - 160),
        'T2_cap1_to_T0': ['T2_cap1'] * 160 + ['T0_geometry'] * (K - 160),
        'T0_T1cap1_T0': ['T0_geometry'] * 120 + ['T1_cap1'] * 180 + ['T0_geometry'] * (K - 300),
    }

    rows_res, rows_sw, rows_dist = [], [], []
    spec = LOCKED_CONFIG['bdsr_async_plus']
    sp_rd = LOCKED_SOTA_CONFIG['rdif']

    for sc_name in ('clock_jump', 'storm_100'):
        sc_obj = next(s for s in design['scenarios'] if s['name'] == sc_name)
        for rep in range(3):
            raw = construct_observations(cfg, seed_day, sc_obj, rep, product)
            du = np.random.default_rng(np.random.SeedSequence([cfg['experiment_seed'], seed_day, rep, 260])).random(visible.shape)
            for tr_name, sched in transitions.items():
                deliv = _simulate_piecewise_delivery(pairs, raw['x'].shape[1], raw['time_s'], visible, distance,
                                                     raw['available'], raw['z'], raw['sigma'], proto['modes'], sched, du)
                obs_phys = dict(ij=pairs, time_s=raw['time_s'], available=deliv['available'],
                                z=deliv['z'], sigma=deliv['sigma'],
                                geom=np.zeros_like(deliv['sigma']), hw=np.zeros_like(deliv['sigma']))
                obs_norm = dict(ij=pairs, time_s=raw['time_s'], available=deliv['available'],
                                z=deliv['z'] / scale, sigma=deliv['sigma'] / scale,
                                geom=np.zeros_like(deliv['sigma']), hw=np.zeros_like(deliv['sigma']))

                res_ba = _run_core(obs_norm, cfg, method='bdsr_async')
                est_ba = res_ba['estimate'] * scale
                mem_traj, q_trace = _run_edge_memory_track(
                    obs_norm, cfg, q_ns=spec['edge_memory_q_ns'], nu=spec['edge_memory_nu'], gain=spec['edge_memory_gain']
                )
                est_st = mem_traj * scale
                est_rdif = sota_run(obs_phys, method='rdif', process_sd_ns_per_step=sp_rd['process_sd_ns_per_step'],
                                    huber_c=sp_rd['huber_c'], consensus_gain=sp_rd['consensus_gain'],
                                    irls_iters=sp_rd['irls_iters'])['estimate']

                init_dense = sched[0] in ('T0_geometry', 'T1_cap4')
                est_static = est_ba if init_dense else est_st
                k_vec = np.arange(K)
                warm = int(spec['quorum_warmup_steps'])
                thr = float(spec['quorum_threshold'])

                # 1. Exact frozen coordinated global-quorum selector
                use_dyn = (k_vec >= warm) & (q_trace < thr)
                est_dyn = np.where(use_dyn[:, None, None], est_st, est_ba)

                # 2. Coordinated EMA with hysteresis [0.45, 0.55]
                use_hyst = np.zeros(K, dtype=bool)
                st_h = False
                for kk in range(K):
                    if kk >= warm:
                        if not st_h and q_trace[kk] < 0.45:
                            st_h = True
                        elif st_h and q_trace[kk] >= 0.55:
                            st_h = False
                    use_hyst[kk] = st_h
                est_hyst = np.where(use_hyst[:, None, None], est_st, est_ba)

                # 3. Genuine distributed LWW-bitset dissemination over active links
                dist_out = _run_distributed_lww_bitset_quorum(obs_norm, cfg, q_trace, warmup=warm, thr=thr)
                s_nodes = dist_out['s_nodes']
                est_lww = np.where(s_nodes[:, :, None], est_st, est_ba)
                _record_dist_audit(rows_dist, tr_name, sc_name, date_str, sys_name, rep, q_trace, dist_out, use_dyn)

                # 4. Causal bumpless transfer (Track B -> A state handoff + <=20 ns blend A -> B)
                est_bump, use_bump, est_a_bump = _run_bumpless_handoff(obs_norm, cfg, mem_traj, q_trace, scale, warmup=warm)
                est_bump_w8, use_bump_w8, est_a_w8 = _run_bumpless_handoff(obs_norm, cfg, mem_traj, q_trace, scale, warmup=8)

                arms = {
                    'fixed_bdsr_async': (est_ba, None, None),
                    'fixed_student_t': (est_st, None, None),
                    'fixed_rdif': (est_rdif, None, None),
                    'switch_rdif': (np.where(use_dyn[:,None,None],est_rdif,est_ba),use_dyn,est_ba),
                    'static_initial_select': (est_static, np.full(K, not init_dense), None),
                    'dynamic_bdsr_async_plus': (est_dyn, use_dyn, est_ba),
                    'hyst_045_055_async_plus': (est_hyst, use_hyst, est_ba),
                    'lww_bitset_async_plus': (est_lww, np.mean(s_nodes, axis=1) >= 0.5, est_ba),
                    'bumpless_handoff_async_plus': (est_bump, use_bump, est_a_bump),
                    'bumpless_early_warm8_async_plus': (est_bump_w8, use_bump_w8, est_a_w8),
                }

                for arm_name, (est_arm, mask_arm, est_a_ref) in arms.items():
                    m_vals = compute_aerospace_metrics(est_arm, raw['x'], raw['time_s'], cfg)
                    if arm_name == 'lww_bitset_async_plus':
                        toggles = int(np.mean(np.sum(s_nodes[1:] != s_nodes[:-1], axis=0)))
                    elif mask_arm is not None:
                        toggles = int(np.sum(mask_arm[1:] != mask_arm[:-1]))
                    else:
                        toggles = 0
                    rows_res.append(dict(
                        transition=tr_name, date=date_str, system=sys_name, scenario=sc_name, rep=rep,
                        strategy=arm_name, toggles=toggles, **m_vals,
                    ))
                    if arm_name in ('dynamic_bdsr_async_plus', 'hyst_045_055_async_plus',
                                    'lww_bitset_async_plus', 'bumpless_handoff_async_plus',
                                    'bumpless_early_warm8_async_plus'):
                        _log_transients(rows_sw, tr_name, sc_name, arm_name, date_str, sys_name, rep,
                                        est_arm, mask_arm, est_a_ref, est_st, raw['x'])

            # 5. Boundary-quorum stochastic thinning (~50%) on T1_cap4
            if sc_name == 'storm_100':
                rng_b = np.random.default_rng(np.random.SeedSequence([20261204, seed_day, rep]))
                thin = visible & (rng_b.random(visible.shape) >= 0.45)
                deliv_b = _simulate_piecewise_delivery(pairs, raw['x'].shape[1], raw['time_s'], thin, distance,
                                                       raw['available'], raw['z'], raw['sigma'], proto['modes'], ['T1_cap4'] * K, du)
                obs_b = dict(ij=pairs, time_s=raw['time_s'], available=deliv_b['available'],
                             z=deliv_b['z'] / scale, sigma=deliv_b['sigma'] / scale,
                             geom=np.zeros_like(deliv_b['sigma']), hw=np.zeros_like(deliv_b['sigma']))
                obs_bp = dict(ij=pairs, time_s=raw['time_s'], available=deliv_b['available'],
                              z=deliv_b['z'], sigma=deliv_b['sigma'],
                              geom=np.zeros_like(deliv_b['sigma']), hw=np.zeros_like(deliv_b['sigma']))
                est_ba_b = _run_core(obs_b, cfg, method='bdsr_async')['estimate'] * scale
                mem_b, qt_b = _run_edge_memory_track(obs_b, cfg, q_ns=0.001, nu=3.0, gain=0.5)
                est_st_b = mem_b * scale
                est_rd_b = sota_run(obs_bp, method='rdif', process_sd_ns_per_step=0.01, huber_c=4.0, consensus_gain=0.0, irls_iters=2)['estimate']
                use_d = (np.arange(K) >= 30) & (qt_b < 0.50)
                est_d = np.where(use_d[:, None, None], est_st_b, est_ba_b)
                dist_b = _run_distributed_lww_bitset_quorum(obs_b, cfg, qt_b, warmup=30, thr=0.50)
                _record_dist_audit(rows_dist, 'T1_boundary_q050', sc_name, date_str, sys_name, rep, qt_b, dist_b, use_d)
                est_lww_b = np.where(dist_b['s_nodes'][:, :, None], est_st_b, est_ba_b)
                est_bmp_b, use_bmp_b, _ = _run_bumpless_handoff(obs_b, cfg, mem_b, qt_b, scale, warmup=30)
                use_h = np.zeros(K, dtype=bool); sh = False
                for kk in range(K):
                    if kk >= 30:
                        if not sh and qt_b[kk] < 0.45: sh = True
                        elif sh and qt_b[kk] >= 0.55: sh = False
                    use_h[kk] = sh
                est_h = np.where(use_h[:, None, None], est_st_b, est_ba_b)
                for sn, (ea, mk) in (
                    ('fixed_bdsr_async', (est_ba_b, None)),
                    ('fixed_student_t', (est_st_b, None)),
                    ('fixed_rdif', (est_rd_b, None)),
                    ('switch_rdif', (np.where(use_d[:,None,None],est_rd_b,est_ba_b),use_d)),
                    ('dynamic_bdsr_async_plus', (est_d, use_d)),
                    ('hyst_045_055_async_plus', (est_h, use_h)),
                    ('lww_bitset_async_plus', (est_lww_b, np.mean(dist_b['s_nodes'], axis=1) >= 0.5)),
                    ('bumpless_handoff_async_plus', (est_bmp_b, use_bmp_b)),
                ):
                    mv = compute_aerospace_metrics(ea, raw['x'], raw['time_s'], cfg)
                    tg = int(np.mean(np.sum(dist_b['s_nodes'][1:] != dist_b['s_nodes'][:-1], axis=0))) if sn == 'lww_bitset_async_plus' else (int(np.sum(mk[1:] != mk[:-1])) if mk is not None else 0)
                    rows_res.append(dict(transition='T1_boundary_q050', date=date_str, system=sys_name,
                                         scenario=sc_name, rep=rep, strategy=sn, toggles=tg, **mv))
    return rows_res, rows_sw, rows_dist


def _self_check_replica():
    """Verify step-by-step Track A replica is bit-identical to constructive_observers._run_core."""
    design = json.loads(DESIGN.read_text(encoding='utf-8'))
    proto = json.loads((PUB / 'configs/dynamic_development_protocol.json').read_text(encoding='utf-8'))
    cfg = proto['base_configuration']
    scale = float(cfg['public_protocol']['reference_ns'])
    day = '20251110'
    with np.load(PROC / f'code_reserved/{day}_galileo.npz', allow_pickle=False) as f:
        product = {k: f[k] for k in ('x', 'time_s', 'positions_km', 'satellites')}
    pairs, visible, distance = topology(product['positions_km'], cfg['public_protocol']['neighbors'], 6371.0)
    sc = next(s for s in design['scenarios'] if s['name'] == 'clock_jump')
    raw = construct_observations(cfg, int(day) * 10 + 2, sc, 0, product)
    obs_norm = dict(ij=pairs, time_s=raw['time_s'], available=visible,
                    z=raw['z'] / scale, sigma=raw['sigma'] / scale,
                    geom=np.zeros_like(raw['sigma']), hw=np.zeros_like(raw['sigma']))
    ref = _run_core(obs_norm, cfg, method='bdsr_async')['estimate']
    ref_c = (ref - ref.mean(axis=1, keepdims=True)) * scale
    est_b, _, _ = _run_bumpless_handoff(obs_norm, cfg, np.zeros_like(ref), np.ones(len(raw['time_s'])), scale, lo=-1.0)
    diff = float(np.max(np.abs(ref_c - est_b)))
    assert diff < 1e-12, f'Track A replica drift: {diff}'
    print(f'[Self-Check] Track A causal step-by-step replica parity = {diff:.3e} ns (< 1e-12 OK)')


def generate(out,workers):
    OUT=out
    _self_check_replica()
    t0 = time.time()
    design = json.loads(DESIGN.read_text(encoding='utf-8'))
    tasks = [(d, s) for d in design['reserved_dates'] for s in design['systems']]
    r_all, s_all, d_all = [], [], []
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_w) as pool:
        for rr, ss, dd in pool.map(_run_shard, tasks):
            print(len(r_all), 'adding',len(rr),'in',round(time.time()-t0),'s',flush=True)
            r_all.extend(rr)
            s_all.extend(ss)
            d_all.extend(dd)
    df_r = pd.DataFrame(r_all)
    df_s = pd.DataFrame(s_all)
    df_d = pd.DataFrame(d_all)

    agg_r = df_r.groupby(['transition', 'scenario', 'strategy'], as_index=False).agg(
        records=('offline_attained', 'count'),
        attained_pct=('offline_attained', lambda x: 100.0 * np.mean(x)),
        tail_mean_ns=('tail_mean_rmse_ns', 'mean'),
        post_mean_ns=('post_fault_mean_rmse_ns', 'mean'),
        conf_s=('restricted_confirmation_s', 'mean'),
        toggles_mean=('toggles', 'mean'),
    )
    df_r.to_csv(OUT/'switch_tracks.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    agg_r.to_csv(OUT/'switch_tracks_summary.csv',index=False)
    ledger_df = agg_r[['transition', 'scenario', 'strategy', 'records']].copy()
    ledger_df = ledger_df.rename(columns={'records': 'input_realizations'})
    ledger_df['algorithm_run_outputs'] = ledger_df['input_realizations']
    ledger_df.to_csv(OUT / 'switching_experiment_ledger.csv', index=False)
    df_s.to_csv(OUT / 'switching_transients_raw.csv', index=False)

    agg_s = df_s.groupby(['transition', 'scenario', 'strategy', 'direction'], as_index=False).agg(
        switch_events=('k_switch', 'count'),
        k_switch_mean=('k_switch', 'mean'),
        centered_err_jump_max_ns=('centered_err_jump_max_ns', 'mean'),
        track_disagreement_max_ns=('track_disagreement_max_ns', 'mean'),
        centered_phase_jump_max_ns=('centered_phase_step_max_ns', 'mean'),
        raw_phase_jump_max_ns=('raw_phase_step_max_ns', 'mean'),
        drift_jump_max_ps_s=('drift_jump_max_ps_s', 'mean'),
        gauge_offset_ns=('gauge_offset_ns', 'mean'),
        post10_rmse_ns=('post10_rmse_ns', 'mean'),
    )
    agg_s.to_csv(OUT / 'switching_transients_audit.csv', index=False)

    agg_d = df_d.groupby(['transition', 'scenario'], as_index=False).agg(
        runs=('unanimous_pct', 'count'),
        mean_abs_inst_q_err=('mean_abs_inst_q_err', 'mean'),
        p95_abs_inst_q_err=('p95_abs_inst_q_err', 'mean'),
        mean_abs_ema_q_err=('mean_abs_ema_q_err', 'mean'),
        p95_abs_ema_q_err=('p95_abs_ema_q_err', 'mean'),
        unanimous_pct=('unanimous_pct', 'mean'),
        max_split_window_steps=('max_split_window_steps', 'max'),
        first_node_lag_steps=('first_node_lag_steps', 'mean'),
        last_node_lag_steps=('last_node_lag_steps', 'mean'),
        payload_per_dir_bytes_max=('payload_per_dir_bytes', 'max'),
        payload_bidir_bytes_max=('payload_bidir_bytes', 'max'),
        max_finite_age_epochs=('max_finite_age_epochs', 'max'),
        expired_tx_total=('expired_tx_count', 'sum'),
        unknown_tx_total=('unknown_tx_count', 'sum'),
    )
    agg_d.to_csv(OUT / 'switching_distributed_quorum_audit.csv', index=False)

    assert len(df_r)==2448 and len(agg_r)==68
    assert (agg_r.records==36).all()
    k=['transition','scenario','strategy']
    a=agg_r[agg_r.strategy!='switch_rdif'].set_index(k).sort_index()
    ref=pd.read_csv(PUB/'results_summary/switching_regime_results.csv').set_index(k).sort_index()
    assert len(a)==61 and a.index.equals(ref.index)
    err=(ref-a).abs()
    err.to_csv(OUT/'switch_track_checks.csv')
    print('max absolute differences vs archived cells',err.max(),flush=True)
    print(agg_r[agg_r.strategy.isin(['switch_rdif','dynamic_bdsr_async_plus'])].to_string(index=False))
    assert err.max().max()<1.e-8
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=DIR/'results')
    ap.add_argument('--workers',type=int,default=4)
    a=ap.parse_args()
    out=a.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    generate(out,a.workers)
