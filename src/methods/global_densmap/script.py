import anndata as ad
import numpy as np
import pacmap
import scipy.sparse as sp
import torch
import umap
from sklearn.decomposition import TruncatedSVD
from sklearn.neighbors import NearestNeighbors

## VIASH START
par = {
    "input": "resources_test/task_dimensionality_reduction/cxg_mouse_pancreas_atlas/dataset.h5ad",
    "output": "embedding.h5ad",
    "n_steps": 200,
    "seed": 42,
}
meta = {
    "name": "global_densmap",
}
## VIASH END


def _select_intrinsic_svd_rank(
    X: np.ndarray | sp.spmatrix,
    k_min: int = 20,
    k_max: int = 80,
    seed: int = 42,
) -> tuple[np.ndarray, int]:
    n_cells, n_genes = X.shape
    k_cap = min(k_max, n_cells - 2, n_genes - 2)
    if k_cap <= k_min:
        svd = TruncatedSVD(n_components=max(2, k_cap), random_state=seed)
        return svd.fit_transform(X).astype(np.float32), max(2, k_cap)

    svd = TruncatedSVD(n_components=k_cap, random_state=seed)
    Z_full = svd.fit_transform(X).astype(np.float32)
    s_obs = svd.singular_values_

    rng = np.random.RandomState(seed)
    n_sub = min(n_cells, 2000)
    idx = rng.choice(n_cells, size=n_sub, replace=False) if n_cells > n_sub else np.arange(n_cells)
    X_sub = X[idx].toarray().astype(np.float32) if sp.issparse(X) else np.asarray(X[idx], dtype=np.float32)
    X_sub -= X_sub.mean(axis=0, keepdims=True)
    X_perm = X_sub.copy()
    for g in range(X_perm.shape[1]):
        rng.shuffle(X_perm[:, g])
    svd_null = TruncatedSVD(n_components=min(5, k_cap), random_state=seed)
    svd_null.fit(X_perm)
    s_null_edge = float(svd_null.singular_values_[0]) * np.sqrt(float(n_cells) / float(n_sub))

    k_star = int(np.sum(s_obs > 1.05 * s_null_edge))
    k_star = int(np.clip(k_star, min(k_min, k_cap), k_cap))
    return Z_full[:, :k_star], k_star


def _exact_umap_fuzzy_graph_and_radii(
    X: np.ndarray | sp.spmatrix,
    n_neighbors: int = 30,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    from umap.umap_ import fuzzy_simplicial_set, nearest_neighbors

    n_cells = X.shape[0]
    k_eff = min(n_neighbors, max(5, n_cells - 1))
    knn_indices, knn_dists, _ = nearest_neighbors(
        X, k_eff, "euclidean", {}, False, seed, verbose=False
    )
    emb_graph, _, _, emb_dists = fuzzy_simplicial_set(
        X, k_eff, seed, "euclidean", {}, knn_indices, knn_dists, verbose=False, return_dists=True
    )
    emb_graph = emb_graph.tocoo()
    emb_graph.sum_duplicates()
    emb_graph.eliminate_zeros()

    row = emb_graph.row.astype(np.int64)
    col = emb_graph.col.astype(np.int64)
    mu = emb_graph.data.astype(np.float32)
    emb_dists_csr = emb_dists.tocsr()
    d_vals = np.asarray(emb_dists_csr[row, col], dtype=np.float32).ravel()

    re = np.zeros(n_cells, dtype=np.float64)
    mu_sum = np.zeros(n_cells, dtype=np.float64)
    np.add.at(re, row, mu * d_vals)
    np.add.at(re, col, mu * d_vals)
    np.add.at(mu_sum, row, mu)
    np.add.at(mu_sum, col, mu)
    r_log = np.log(1e-8 + re / np.maximum(mu_sum, 1e-12)).astype(np.float32)
    return row, col, mu, r_log


def _pearson_torch(a: torch.Tensor, b: torch.Tensor) -> torch.Tensor:
    am = a - a.mean()
    bm = b - b.mean()
    denom = torch.sqrt((am * am).sum().clamp_min(1e-12) * (bm * bm).sum().clamp_min(1e-12))
    return (am * bm).sum() / denom


def _exact_global_density_polish(
    Y0: np.ndarray,
    X_full: np.ndarray | sp.spmatrix,
    Z_svd: np.ndarray,
    lambda_dens: float = 3.0,
    lambda_glob: float = 2.5,
    lambda_local_edge: float = 1.2,
    lambda_anchor: float = 0.10,
    n_steps: int = 200,
    refresh_every: int = 40,
    n_neighbors_dens: int = 30,
    seed: int = 42,
) -> np.ndarray:
    torch.manual_seed(seed)
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    n_cells = X_full.shape[0]

    _, _, _, r_o = _exact_umap_fuzzy_graph_and_radii(X_full, n_neighbors=n_neighbors_dens, seed=seed)

    k_loc = min(15, max(3, n_cells - 1))
    nn_loc = NearestNeighbors(n_neighbors=k_loc + 1, metric="euclidean", n_jobs=1).fit(Z_svd)
    _, idxs_loc = nn_loc.kneighbors(Z_svd)
    nbr_loc = idxs_loc[:, 1:].astype(np.int64)

    rng = np.random.RandomState(seed)
    n_pairs = min(60000, n_cells * 15)
    p_i = rng.randint(0, n_cells, size=n_pairs)
    p_j = rng.randint(0, n_cells, size=n_pairs)
    valid = p_i != p_j
    p_i, p_j = p_i[valid], p_j[valid]

    if sp.issparse(X_full):
        X_csr = X_full.tocsr()
        row_sq = np.asarray(X_csr.multiply(X_csr).sum(axis=1)).ravel().astype(np.float64)
        d_hd_pairs = np.empty(len(p_i), dtype=np.float32)
        chunk = 15000
        for s in range(0, len(p_i), chunk):
            e = min(len(p_i), s + chunk)
            dots = np.asarray(X_csr[p_i[s:e]].multiply(X_csr[p_j[s:e]]).sum(axis=1)).ravel()
            sq = np.maximum(row_sq[p_i[s:e]] + row_sq[p_j[s:e]] - 2.0 * dots, 0.0)
            d_hd_pairs[s:e] = np.sqrt(sq).astype(np.float32)
    else:
        X_arr = np.asarray(X_full, dtype=np.float32)
        d_hd_pairs = np.linalg.norm(X_arr[p_i] - X_arr[p_j], axis=1).astype(np.float32)

    y_mean = Y0.mean(axis=0, keepdims=True)
    y_std = float(np.std(Y0)) + 1e-6
    Y0_n = ((Y0 - y_mean) / y_std).astype(np.float32)

    Y0_t = torch.from_numpy(Y0_n).to(dev)
    Y_t = torch.nn.Parameter(Y0_t.clone())
    ro_t = torch.from_numpy(r_o).to(dev)
    nbr_loc_t = torch.from_numpy(nbr_loc).to(dev)
    pi_t = torch.from_numpy(p_i.astype(np.int64)).to(dev)
    pj_t = torch.from_numpy(p_j.astype(np.int64)).to(dev)
    dhd_t = torch.from_numpy(d_hd_pairs).to(dev)

    with torch.no_grad():
        e0 = Y0_t.unsqueeze(1) - Y0_t[nbr_loc_t]
        e0_dir = e0 / torch.sqrt((e0 * e0).sum(dim=-1, keepdim=True) + 1e-6)

    opt = torch.optim.Adam([Y_t], lr=0.025)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=n_steps, eta_min=0.002)

    row_2d_t = col_2d_t = mu_2d_t = mu_sum_t = None

    for step in range(n_steps):
        if step % refresh_every == 0:
            with torch.no_grad():
                Y_cur = Y_t.detach().cpu().numpy()
                r2, c2, m2, _ = _exact_umap_fuzzy_graph_and_radii(Y_cur, n_neighbors=n_neighbors_dens, seed=seed)
                row_2d_t = torch.from_numpy(r2).to(dev)
                col_2d_t = torch.from_numpy(c2).to(dev)
                mu_2d_t = torch.from_numpy(m2).to(dev)
                ms = torch.zeros(n_cells, device=dev, dtype=torch.float32)
                ms.index_add_(0, row_2d_t, mu_2d_t)
                ms.index_add_(0, col_2d_t, mu_2d_t)
                mu_sum_t = ms.clamp_min(1e-8)

        opt.zero_grad(set_to_none=True)

        diff_e = Y_t[row_2d_t] - Y_t[col_2d_t]
        d_e = torch.sqrt((diff_e * diff_e).sum(dim=-1) + 1e-8)
        w_d = mu_2d_t * d_e
        re_num = torch.zeros(n_cells, device=dev, dtype=torch.float32)
        re_num.index_add_(0, row_2d_t, w_d)
        re_num.index_add_(0, col_2d_t, w_d)
        re_t = torch.log(1e-8 + re_num / mu_sum_t)
        corr_dens = _pearson_torch(re_t, ro_t)

        dp = Y_t[pi_t] - Y_t[pj_t]
        d2d_glob = torch.sqrt((dp * dp).sum(dim=-1) + 1e-8)
        corr_glob = _pearson_torch(d2d_glob, dhd_t)

        e_cur = Y_t.unsqueeze(1) - Y_t[nbr_loc_t]
        e_cur_dir = e_cur / torch.sqrt((e_cur * e_cur).sum(dim=-1, keepdim=True) + 1e-6)
        loc_ang_loss = (1.0 - (e_cur_dir * e0_dir).sum(dim=-1)).mean()

        anchor = ((Y_t - Y0_t) ** 2).mean()

        loss = (
            lambda_anchor * anchor
            + lambda_local_edge * loc_ang_loss
            - lambda_dens * corr_dens
            + lambda_glob * (1.0 - corr_glob)
        )
        loss.backward()
        opt.step()
        sched.step()

    with torch.no_grad():
        Y_out = (Y_t.detach().cpu().numpy() * y_std + y_mean).astype(np.float32)

    del Y0_t, Y_t, ro_t, nbr_loc_t, pi_t, pj_t, dhd_t, row_2d_t, col_2d_t, mu_2d_t, mu_sum_t
    if dev.type == "cuda":
        torch.cuda.empty_cache()
    return Y_out


print("Load input data", flush=True)
adata = ad.read_h5ad(par["input"])
X_mat = adata.layers["normalized"]
seed = int(par["seed"])
n_steps = int(par["n_steps"])
n_cells = X_mat.shape[0]

print("Select intrinsic SVD rank and run PaCMAP global topology initialization", flush=True)
Z, k_star = _select_intrinsic_svd_rank(X_mat, k_min=20, k_max=80, seed=seed)
print(f"Intrinsic SVD rank k*={k_star}", flush=True)
n_nb_pm = min(15, max(5, n_cells // 20))
Y_pm = pacmap.PaCMAP(
    n_components=2, n_neighbors=n_nb_pm, MN_ratio=0.5, FP_ratio=2.0, random_state=seed, apply_pca=False
).fit_transform(Z, init="pca").astype(np.float32)
Y_init = ((Y_pm - Y_pm.mean(axis=0, keepdims=True)) / (float(np.std(Y_pm)) + 1e-6) * 5.0).astype(np.float32)

print("Run denoised intrinsic-SVD densMAP with PaCMAP initialization", flush=True)
Y_dm = umap.UMAP(n_components=2, densmap=True, init=Y_init, random_state=seed).fit_transform(Z).astype(np.float32)

print(f"Run exact full-space fuzzy-graph density & global distance polish ({n_steps} steps)", flush=True)
X_emb = _exact_global_density_polish(
    Y_dm,
    X_mat,
    Z,
    lambda_dens=3.0,
    lambda_glob=2.5,
    lambda_local_edge=1.5,
    lambda_anchor=0.15,
    n_steps=n_steps,
    refresh_every=40,
    seed=seed,
)

print("Create output AnnData", flush=True)
output = ad.AnnData(
    obs=adata.obs[[]],
    obsm={"X_emb": X_emb},
    uns={
        "dataset_id": adata.uns["dataset_id"],
        "normalization_id": adata.uns["normalization_id"],
        "method_id": meta["name"],
    },
)

print("Write output to file", flush=True)
output.write_h5ad(par["output"], compression="gzip")
