"""Ten-node secant reference-shift counterexample for Proposition 3."""
import numpy as np
from constructive_observers import run

def replay(case, cfg):
    phase = np.zeros((100, 10))
    phase[62:, 1] = 30 + 5 * np.arange(len(phase) - 62)
    if case == "extra_phase":
        phase[90:, 0] = 30
    if case == "balanced":
        change = 30 + 5 * np.arange(len(phase) - 90)
        phase[90:, 0] = change
        phase[90:, 2] = -change

    i, j = np.triu_indices(10, 1)
    z = phase[:, i] - phase[:, j]
    obs = dict(ij=np.array([i, j]), time_s=cfg["dt_s"] * np.arange(len(phase)),
               z=z, available=np.ones_like(z, dtype=bool), sigma=np.zeros_like(z),
               geom=np.zeros_like(z), hw=np.zeros_like(z))
    out = run(obs, cfg, method="bdsr")
    centered = phase - phase.mean(axis=1, keepdims=True)
    pred = np.zeros_like(phase)
    pred[1:] = out["estimate"][:-1].sum(axis=2)
    common = pred.mean(axis=1)
    needed = cfg["algorithm"]["quarantine_steps"]
    releases = list(zip(*np.where(out["events"] == 2)))
    expected = [(64, 1)]
    if case in ("extra_phase", "balanced"):
        expected.append((92, 0))
    if case == "balanced":
        expected.append((92, 2))
    assert releases == expected
    for end, u in releases:
        start = end - needed + 1
        epochs = np.arange(start, end + 1)
        detected = out["events"][start] == 1
        assert detected[u] and not np.any(out["events"][start + 1:end])
        peers = np.flatnonzero(~detected)
        candidates = pred[epochs][:, peers] + phase[epochs, u, None] - phase[epochs][:, peers]
        # All admitted peers give the same candidate here, so the Huber center is exact.
        centers = candidates[:, 0]
        np.testing.assert_allclose(candidates, np.broadcast_to(centers[:, None], candidates.shape), atol=1e-11, rtol=0)
        np.testing.assert_allclose(centers[-1], out["estimate"][end, u, 0], atol=1e-11, rtol=0)
        np.testing.assert_allclose(np.diff(centers, n=2), 0, atol=1e-11)
        span = end - start
        slope = (centers[-1] - centers[0]) / span
        drift = centered[end, u] - centered[end - 1, u]
        common_rate = (common[end] - common[start]) / span
        eps = np.abs(centers - common[epochs] - centered[epochs, u])
        curvature = np.max(np.abs(np.diff(centered[epochs, u], n=2)))
        bound = (eps[0] + eps[-1]) / span + (span - 1) * curvature / 2
        raw_error = abs(slope - drift)
        corrected = abs(slope - common_rate - drift)
        written = abs(out["drift_resets"][end, u]) > 1e-11
        assert corrected <= bound + 1e-11
        if case == "balanced" and end == 92:
            assert written and raw_error > bound + 0.49
        print(f"{case},{end},{u},{slope:.8g},{drift:.8g},{common_rate:.8g},"
              f"{eps[0]:.8g},{eps[-1]:.8g},{raw_error:.8g},{corrected:.8g},{bound:.8g},{int(written)}")
