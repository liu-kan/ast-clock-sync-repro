"""Reset trace and DKCF finite-horizon matrix product verification."""
from service import PKG, np, pd
import inspect
import external_sota_observers as sota
from theory_checks import nominal as diagnosis, trace as theory

def edited(function, changes, **additional_globals):
    source = inspect.getsource(function)
    for old, new in changes:
        if source.count(old) != 1:
            raise ValueError(f"Unexpected source for {function.__name__}: {old}")
        source = source.replace(old, new)
    scope = dict(function.__globals__, **additional_globals)
    exec(compile(source, "<science audit>", "exec"), scope)
    return scope[function.__name__]


def reset_table(scratch):
    events = []
    case_id = {}
    marker = "                                prop3_checks += 1"
    extra = """                                record.append(dict(case=case_id["value"], node=node, t0=t0, t2=t2,
                                    raw_error_ns_step=abs(d02-d_true[t2,node])*scale,
                                    centered_error_ns_step=emp_sec*scale, common_slope_ns_step=h_shift*scale/(t2-t0),
                                    centered_bound_ns_step=bnd_sec*scale, applied=abs(d02-predicted[node,1])>drift_gate))
"""
    traced = edited(theory.run_bdsr_with_theory_trace, [
        ("np.argsort(-ks_b)", "np.argsort(-ks_b, kind='stable')"), (marker, extra + marker)],
        record=events, case_id=case_id)
    start = "        tr = run_bdsr_with_theory_trace"
    main = edited(theory.main, [(start, "        case_id['value']='/'.join((day,sys_name,sc_name,net_name,m_name))\n"+start)],
                  case_id=case_id, OUT_DIR=scratch, run_bdsr_with_theory_trace=traced)
    main()
    return pd.DataFrame(events)


def directed_laplacian(n, i, j, weight_i, weight_j):
    matrix = np.zeros((n, n))
    for row, col, value in [(i,i,weight_i), (i,j,-weight_i), (j,j,weight_j), (j,i,-weight_j)]:
        np.add.at(matrix, (row,col), value)
    return matrix


def product_table():
    obs, raw = diagnosis.main()
    matrices = []

    def capture(k, n, i, j, var_i, var_j, weight, gain, p):
        if k == 0:
            return
        identity = np.eye(n)
        projection = identity - np.ones((n,n))/n
        v = p[:,0,0]
        phase = identity - directed_laplacian(n, i, j,
            v[i]/var_i + gain*v[i]/(v[i]+1e-6)*weight, v[j]/var_j + gain*v[j]/(v[j]+1e-6)*weight)
        drift = directed_laplacian(n, i, j, p[i,1,0]/var_i, p[j,1,0]/var_j)
        h = projection @ phase @ projection
        matrices.append(np.block([[h,h],[-projection@drift@projection,projection@(identity-drift)@projection]]))

    anchor = "                dx = P_new[:, :, 0] * info_v0[:, None]\n                if consensus_gain > 0.0:\n                    cons_b"
    traced = edited(sota.run, [(anchor, "                capture(k,n,ui,uj,r_eff_i,r_eff_j,metropolis_w,consensus_gain,P_new)\n"+anchor)],
                    capture=capture)
    rows = []
    for q, gain in [(.05,.5), (.05,.2), (.001,.5)]:
        matrices.clear()
        kwargs = dict(method="dkcf", process_sd_ns_per_step=q, consensus_gain=gain)
        estimate = traced(obs, **kwargs)["estimate"]
        error = estimate[:,:,0] - raw["x"][:,:,0]
        centered = error - error.mean(axis=1, keepdims=True)
        rmse = np.sqrt(np.mean(centered**2, axis=1))
        n = error.shape[1]
        projection = np.eye(n)-np.ones((n,n))/n
        product = np.kron(np.eye(2), projection)
        assert len(matrices) == len(rmse)-1
        v = np.sin(np.arange(n))
        v -= v.mean()
        direct = edited(sota.run, [("        trajectory[k] = x_hat",
            "        if k == 0: x_hat[:,0] = v\n        trajectory[k] = x_hat")], v=v)
        simulated = direct(dict(obs, z=np.zeros_like(obs["z"])), **kwargs)["estimate"]
        state = np.r_[v, 0*v]
        for k, matrix in enumerate(matrices, 1):
            product = matrix @ product
            state = matrix @ state
            assert np.linalg.norm(simulated[k].T.ravel()-state) < 2e-8*max(1,np.linalg.norm(state))
        def first_cross(level):
            hits = np.flatnonzero(rmse > level)
            return int(hits[0]) if hits.size else None
        rows.append(dict(q=q, gain=gain, epochs_after_initialization=len(matrices),
                         max_single_epoch_rho=max(max(abs(np.linalg.eigvals(m))) for m in matrices),
                         product_norm_2=np.linalg.norm(product,2), first_100_ns=first_cross(100),
                         first_1000_ns=first_cross(1000), rmse_ns_epoch_50=rmse[50], last_rmse_ns=rmse[-1]))
    return pd.DataFrame(rows)
