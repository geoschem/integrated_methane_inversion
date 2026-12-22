# Description: Script to perform inversion using lognormal errors
# Usage: python lognormal_invert.py <path_to_config_file> <path_to_state_vector_file> <jacobian_sf>
# Inputs:
#       path_to_config_file: path to yaml config file
#       path_to_state_vector_file: path to state vector netcdf file
#       jacobian_sf: (optional) path to numpy array of scale factors for jacobian

import os
import sys
from itertools import product
import numpy as np
import xarray as xr
from netCDF4 import Dataset
from src.inversion_scripts.utils import ensure_float_list, get_last_roi_element
from src.inversion_scripts.make_gridded_posterior import make_gridded_posterior
from src.utilities.config_utils import load_config


def build_lognormal_prior_cov(config, sa, n):
    """Log-space prior covariance (n, n) for the lognormal ROI elements, and the per-element mean->median
    shift prior_scale = exp(-diag(lnSa) / 2). When OffDiagonalPriorCov is set, convert the aggregate_preserving
    covariance (prior_norm_error_covariance.npz) to log space via Sigma_ln = ln(1 + Sa_rel), with
    Sa_rel = diag(sigma) C diag(sigma) and sigma = PriorError * sigma_scale -- the relationship that makes a
    lognormal scale factor reproduce the same arithmetic relative covariance -- then repair to nearest PSD.
    Otherwise fall back to a uniform diagonal prior (PriorError as a geometric std)."""
    use_btr = str(config.get("OffDiagonalPriorCov", False)).strip().lower() in ("true", "1", "yes")
    if use_btr and os.path.exists("prior_norm_error_covariance.npz"):
        with np.load("prior_norm_error_covariance.npz") as d:
            C = np.asarray(d["covariance"], dtype=float)                 # unit-diagonal correlation
            sigma_scale = (np.asarray(d["sigma_scale"], dtype=float)
                           if "sigma_scale" in d.files else np.ones(C.shape[0], dtype=float))
        if C.shape[0] < n or sigma_scale.shape[0] < n:
            raise ValueError(
                f"Prebuilt prior covariance ({C.shape[0]}) smaller than the lognormal ROI block ({n})."
            )
        C = C[:n, :n]                                                    # ROI (non-buffer) block, sorted-id order
        sigma_rel = float(sa) * sigma_scale[:n]                          # per-element relative sigma
        Sa_rel = (sigma_rel[:, None] * C) * sigma_rel[None, :]           # relative (scale-factor) covariance
        lnSa = np.log1p(Sa_rel)                                          # Sigma_ln = ln(1 + Sa_rel)
        lnSa = 0.5 * (lnSa + lnSa.T)                                     # symmetrise
        w, V = np.linalg.eigh(lnSa)                                      # nearest-PSD repair in log space
        lnSa = (V * np.clip(w, 1.0e-10, None)) @ V.T
        print(f"  lognormal prior: converted aggregate_preserving Sa_rel -> log space via ln(1+Sa_rel) (n={n})")
    else:
        lnSa = (np.log(float(sa)) ** 2) * np.eye(n)                      # diagonal; PriorError as a geometric std
    prior_scale = np.exp(-0.5 * np.diag(lnSa))                          # per-element mean->median shift
    return lnSa, prior_scale


def lognormal_invert(config, state_vector_filepath, jacobian_sf):
    """
    Description:
        Run inversion using lognormal errors following method from eqn 2 of
        Chen et al., 2022 https://doi.org/10.5194/acp-22-10809-2022
        Outputs inversion results to netcdf files.
    Arguments:
        config                [Dict]   : dictionary of config variables
        state_vector_filepath [String] : path to state vector netcdf file
        jacobian_sf           [String] : path to numpy array of scale factors
    """
    results_save_path = f"inversion_result_ln.nc"
    # dictionary to store inversion results
    results_dict = {
        "xhat": [],
        "lnxn": [],
        "S_post": [],
        "A": [],
        "Ja_normalized": [],
        "prior_err": [],
        "obs_err": [],
        "gamma": [],
        "prior_err_bc": [],
        "prior_err_oh": [],
        "prior_err_buffer": [],
    }

    state_vector = xr.load_dataset(state_vector_filepath).squeeze()
    state_vector_labels = state_vector["StateVector"]

    # used to determine convergence of xn 5e-3 is .5%
    convergence_threshold = 5e-3

    # Load in the observation and background data
    ds = np.load("obs_satellite.npz")
    y = np.array(ds["obs_satellite"])
    ds = np.load("gc_bkgd.npz")
    ybkg = np.array(ds["gc_bkgd"])
    ds = np.load("full_jacobian_K.npz")
    K_full = ds['K']
    K_full *= 1e9
    del ds

    # We only solve using lognormal errors for state vector elements
    # within the domain of interest, not the buffer elements, the
    # BC elements, or OH optimization. So, to do this we split K into
    # two matrices, one for the lognormal elements, and one for the
    # normal elements.
    optimize_bcs = config["OptimizeBCs"]
    optimize_oh = config["OptimizeOH"]
    is_regional = config["isRegional"]
    if optimize_oh:
        if is_regional:
            OH_element_num = 1
        else:
            OH_element_num = 2
    else:
        OH_element_num = 0
    BC_element_num = 4 if optimize_bcs else 0
    num_sv_elems = (
        int(state_vector_labels.max().item()) + BC_element_num + OH_element_num
    )

    buffer_rings = config["BufferRings"] if config["isRegional"] else 0
    last_ROI_element = get_last_roi_element(state_vector, buffer_rings)
    interior = state_vector_labels.where(state_vector_labels <= last_ROI_element)
    num_buffer_elems = int(state_vector_labels.max().item() - interior.max().item())

    num_normal_elems = num_buffer_elems + BC_element_num + OH_element_num

    # Apply scaling matrix if using precomputed Jacobian
    if jacobian_sf is not None:
        scale_factors = np.load(jacobian_sf)
        # apply unit scaling for BC elements and OH elements if using
        if optimize_bcs or optimize_oh:
            scale_factors = np.append(
                scale_factors, np.ones(BC_element_num + OH_element_num)
            )
        K_full *= scale_factors # broadcasts over rows

    # Define Sa, gamma, So, and Sa_bc values to iterate through
    prior_errors = ensure_float_list(config["PriorError"])
    sa_buffer_elems = ensure_float_list(config["PriorErrorBufferElements"])
    sa_bc_vals = ensure_float_list(config["PriorErrorBCs"]) if optimize_bcs else [0.0]
    sa_oh_vals = ensure_float_list(config["PriorErrorOH"]) if optimize_oh else [0.0]
    gamma_vals = ensure_float_list(config["Gamma"])
    obs_err_keys = [
        f"so_{obs_err}" for obs_err in ensure_float_list(config["ObsError"])
    ]

    so_dict = np.load("so_super.npz")

    # Calculate the difference between tropomi and the background
    # simulation, which has no emissions

    y_ybkg_diff = np.swapaxes(y-ybkg, 0, 1)
    # fixed kappa of 10 following Chen et al., 2022 https://doi.org/10.5194/acp-22-10809-2022
    kappa = 10

    # iterate through different combination of gamma, lnsa, and sa_bc
    # TODO: parallelize this once we allow vectorization of these values
    combinations = list(
        product(
            gamma_vals,
            prior_errors,
            obs_err_keys,
            sa_bc_vals,
            sa_buffer_elems,
            sa_oh_vals,
        )
    )
    for gamma, sa, so_key, sa_bc, sa_buffer, sa_oh in combinations:
        # params dict to store hyperparameters
        params = {
            "prior_err": sa,
            "obs_err": float(so_key.removeprefix("so_")),
            "gamma": gamma,
            "prior_err_bc": sa_bc,
            "prior_err_oh": sa_oh,
            "prior_err_buffer": sa_buffer,
        }
        # m is obs dimension
        # N is state vector dimension
        # n is number of state vector elements minus normal elements
        m, N = K_full.shape
        n = N - num_normal_elems

        # The levenberg-marquardt method assumes the prior is the median emission, but priors are typically
        # the mean. We convert to the median with a per-element shift mean_to_median = exp(-diag(lnSa)/2),
        # and take the log-space ROI prior lnSa_ROI (dense when OffDiagonalPriorCov is set) from the same
        # source. Both reduce to the scalar 1/exp(ln(sa)^2/2) and a diagonal ln(sa)^2 prior otherwise.
        lnSa_ROI, mean_to_median = build_lognormal_prior_cov(config, sa, n)
        mean_to_median = mean_to_median.reshape(n, 1)

        # Create base xa and lnxa matrices
        # Note: the resulting xa vector has lognormal elements until the
        # final Buffer, BCs, and OH elements
        xa = np.ones((n, 1)) * 1.0
        lnxa = np.log(xa * mean_to_median) # convert to median

        # Create normal elements for buffer, BCs, and OH
        # BC elements are relative to 0 because they are in concentration space
        # Other elements are in scale factor space where 1 is the prior
        xa_normal_buffer = np.ones((num_buffer_elems, 1)) * 1.0
        xa_normal_BCs = np.ones((BC_element_num, 1)) * 0.0
        xa_normal_OH = np.ones((OH_element_num, 1)) * 1.0
        xa_normal = np.concatenate(
            (xa_normal_buffer, xa_normal_BCs, xa_normal_OH), axis=0
        )

        # concatenate normal elements to xa and lnxa
        xa = np.concatenate((xa, xa_normal), axis=0)
        lnxa = np.concatenate((lnxa, xa_normal), axis=0)

        # get the So matrix
        so = so_dict[so_key]

        # For the buffer elems, BCs, and OH elements
        # we apply a different Sa value
        # In the most basic we only generate Sa for buffer elements
        base_sa_normal = sa_buffer**2 * np.ones(
            (num_normal_elems - (BC_element_num + OH_element_num), 1)
        )

        # conditionally add BC and OH elements
        if optimize_bcs:
            bc_errors = sa_bc**2 * np.ones((BC_element_num, 1))
            base_sa_normal = np.concatenate((base_sa_normal, bc_errors), axis=0)

        if optimize_oh:
            oh_errors = sa_oh**2 * np.ones((OH_element_num, 1))
            # weight the OH term(s) following Maasakkers et al. (2019)
            oh_weight = OH_element_num / (num_normal_elems - OH_element_num)
            oh_errors_constraint = (oh_weight * sa_oh**2) * np.ones((OH_element_num, 1))
            sa_normal = np.concatenate(
                (base_sa_normal, oh_errors), axis=0
            )  # unweighted Sa vector
            sa_normal_constraint = np.concatenate(
                (base_sa_normal, oh_errors_constraint), axis=0
            )  # weighted Sa vector
        else:
            sa_normal = base_sa_normal.copy()
            sa_normal_constraint = base_sa_normal.copy()

        # Assemble lnSa: the dense ROI block (lnSa_ROI) with the normal elements on the diagonal.
        ntot = n + num_normal_elems
        norm = np.arange(n, ntot)
        lnsa = np.zeros((ntot, ntot))
        lnsa_constraint = np.zeros((ntot, ntot))
        lnsa[:n, :n] = lnSa_ROI
        lnsa_constraint[:n, :n] = lnSa_ROI
        lnsa[norm, norm] = sa_normal.flatten()  # unweighted
        lnsa_constraint[norm, norm] = sa_normal_constraint.flatten()  # weighted
        invlnsa = np.linalg.inv(lnsa)
        invlnsa_constraint = np.linalg.inv(lnsa_constraint)

        # we start with lnxa using the prior values (scale factors of ln(1))
        lnxn = lnxa

        # start with arbitrary value for xn_iteration_pct_diff above .05%
        xn_iteration_pct_diff = 1

        # precompute static matrices
        # Soinv is diagonal and K_prime = K_full @ diag(d), so every large product
        # in the loop reduces to KT_Soinv_K = K^T So^-1 K
        # and KT_Soinv_ybgdiff = K^T So^-1 (y - ybkg)
        print('precomputing static matrices')
        invso_vals = 1.0 / so 
        KT_Soinv_K = np.zeros((N,N))
        KT_Soinv_ybgdiff = np.zeros((N, 1))
        # chunk size for loading matrices. Larger for more speed 
        # but needs more memory.
        chunk = 50000
        for idx_chunk in range(0, m, chunk): # iterate over rows of K and y to load it
            next_chunk = min(idx_chunk + chunk, m)
            Kc = K_full[idx_chunk: next_chunk].astype(np.float64)
            yc = y_ybkg_diff[idx_chunk: next_chunk].astype(np.float64)
            SoinvKc = Kc * invso_vals[idx_chunk: next_chunk, None]
            KT_Soinv_K += Kc.T @ SoinvKc
            KT_Soinv_ybgdiff += SoinvKc.T @ yc
            print(f'\r{(next_chunk / m)*100:0.0f}%   ', end = '')
        print()
        del Kc, yc, SoinvKc



        # Iterate for calculation of ln(xn) until convergence threshold is met (5e-3)
        # We decompose eqn 2 from chen et al into 4 terms
        # term 1: gamma*K'.T@inv(So)@K'
        # term 2: inv((1+kappa)*inv(ln(sa)))
        # term 3: gamma*K'.T@inv(So)@(y_ybkg_diff - K@xn)
        # term 4: -inv(ln(sa))@(ln(xn) - ln(xa))
        # We can then solve for xn iteratively by doing:
        # ln(xn) = x(n-1) + inv(term1+term2)@(term3 + term4)
        # where x(n-1) is the previous iteration of xn until convergence
        print("Status: Iterating to calculate ln(xn)")

        # Initializing the mean of xn
        xnmean = np.concatenate(
            (np.exp(lnxn[:n]) / mean_to_median, lnxn[n:]),
            axis=0,
        )  

        while xn_iteration_pct_diff >= convergence_threshold:


            # for scaling KT_Soinv_K, need ones for normal elems so those don't get changed
            xnmean_scale = np.concatenate((xnmean[:n], np.ones((num_normal_elems, 1))))
            KprimeT_Soinv_Kprime = xnmean_scale * KT_Soinv_K * xnmean_scale.T        

            # Compute the next xn_update
            term1 = gamma * KprimeT_Soinv_Kprime
            term2 = (1 + kappa) * invlnsa_constraint

            # here xn and K need to be the mean
            term3 = gamma * xnmean_scale * (KT_Soinv_ybgdiff - KT_Soinv_K @ xnmean)

            # here lnxn and lnxa are the median
            term4 = invlnsa_constraint @ (lnxn - lnxa)

            # put it all together to calculate lnxn_update
            lnxn_update = lnxn + np.linalg.solve(term1 + term2, term3 - term4)

            # Check for convergence
            xn_iteration_pct_diff = max(
                abs(
                    np.exp(lnxn_update[:n])
                    - np.exp(lnxn[:n])
                )
                / np.exp(lnxn[:n])
            )

            lnxn = lnxn_update

            # posterior error covariance matrix (uses unweighted Sa)
            lns = np.linalg.inv(gamma * KprimeT_Soinv_Kprime + invlnsa)
            dlns = np.diag(lns[:n, :n])

            # Calculate posterior mean xhat
            # this xn is the median returned by the inversion
            # needed for \hat x following Hancock et al. 2025, Eq. 6            
            xn = np.concatenate(
                (np.exp(lnxn[:n]), lnxn[n:]), axis=0
            )
            # Based on Hancock et al. 2025, Eq. 6, but without the median-mean scale for the prior
            xnmean = np.concatenate(
                (
                    xn[:n] * np.exp(dlns / 2)[:,None],
                    xn[n:],
                )
            )

        print("Status: Done Iterating")

        # Averaging kernel (uses unweighted Sa)
        # A = lns @ (gamma K_prime^T Soinv) @ K_prime = gamma * lns @ (K_prime^T Soinv K_prime)
        ak = gamma * lns @ KprimeT_Soinv_Kprime

        # Calculate Ja diagnostic only for domain of interest (ignoring buffer and BC elements)
        # Ja diagnostic is useful for determining regurlarization parameter (gamma)
        Ja = (
            np.transpose(lnxn[:n] - lnxa[:n])
            @ invlnsa[:n, :n]
            @ (lnxn[:n] - lnxa[:n])
        )

        print(
            f"Diagnostics:\n  (Ja: {Ja}, gamma: {gamma}, "
            + f"sa: {sa}, sa_bc: {sa_bc}, sa_oh: {sa_oh_vals} sa_buffer: {sa_buffer})"
        )

        # Append results to results_dict
        xhat = xnmean
        print(f"xhat = {xhat.sum()}")
        results_dict["xhat"].append(xhat.flatten()),
        results_dict["lnxn"].append(lnxn.flatten()),
        results_dict["S_post"].append(lns),
        results_dict["A"].append(ak),
        results_dict["Ja_normalized"].append(Ja.item() / num_sv_elems),
        for k, v in params.items():
            results_dict[k].append(v)

    # Define the default data variables as those with normalized Ja closest to 1
    idx_default_Ja = np.argmin(np.abs(np.array(results_dict["Ja_normalized"]) - 1))
    print(
        f"J_A/n closest to 1: {results_dict['Ja_normalized'][idx_default_Ja]}"
    )

    # Filter ensemble members to only members with Ja between 0.5 and 2
    filter_ens_members = True  # set to False to turn off filtering
    include_ens_members = [
        i for i, Ja in enumerate(results_dict["Ja_normalized"]) if 0.5 <= Ja <= 2.0
    ]

    if filter_ens_members and len(include_ens_members) > 0:
        for k in results_dict.keys():
            results_dict[k] = [results_dict[k][i] for i in include_ens_members]
        # map idx_default_Ja to new filtered index
        idx_default_Ja = include_ens_members.index(idx_default_Ja)
    elif len(include_ens_members) == 0:
        print(
            "Warning: No ensemble members with 0.5 <= J_A/n <= 2.0, "
            + "Returning all members in ensemble. This may lead to suboptimal results."
            + " Consider adding additional ensemble members with different hyperparameters."
        )
    else:
        print(
            "Warning: Returning all members in ensemble without filtering "
            + "Ja/n thresholds [0.5, 2.0]. This may lead to suboptimal results."
            + " Consider adding ensemble filters."
        )

    # Create an xarray dataset to store inversion results
    dataset = xr.Dataset()
    for k, v in results_dict.items():
        v = np.array(v)
        dims = ["ensemble"] + [f"nvar{i}" for i in range(1, v.ndim)]
        dataset[k] = (dims, v)

    # save index number of ens member with J_A/n
    # closes to 1 as the default member
    dataset.attrs = {"default_member_index": idx_default_Ja}

    # ensemble dimension to end
    dataset = dataset.transpose(..., "ensemble")

    # Specify attributes
    dataset.xhat.attrs["long_name"] = "Posterior scaling factors"
    dataset.xhat.attrs["units"] = "1"
    dataset.lnxn.attrs["long_name"] = "Posterior log scaling factors"
    dataset.lnxn.attrs["units"] = "1"
    dataset.S_post.attrs["long_name"] = "Posterior error covariance matrix"
    dataset.S_post.attrs["units"] = "1"
    dataset.A.attrs["long_name"] = "Averaging kernel matrix"
    dataset.A.attrs["units"] = "1"
    dataset.Ja_normalized.attrs["long_name"] = "Normalized cost function Ja/n"
    dataset.Ja_normalized.attrs["units"] = "1"
    dataset.prior_err.attrs["long_name"] = "Prior error (Sa)"
    dataset.prior_err.attrs["units"] = "1"
    dataset.obs_err.attrs["long_name"] = "Observation error (So)"
    dataset.obs_err.attrs["units"] = "ppb"
    dataset.gamma.attrs["long_name"] = "Regularization parameter"
    dataset.gamma.attrs["units"] = "1"
    dataset.prior_err_bc.attrs["long_name"] = "Prior error for BC elements"
    dataset.prior_err_bc.attrs["units"] = "ppb"
    dataset.prior_err_oh.attrs["long_name"] = "Prior error for OH elements"
    dataset.prior_err_oh.attrs["units"] = "1"
    dataset.prior_err_buffer.attrs["long_name"] = "Prior error for buffer elements"
    dataset.prior_err_buffer.attrs["units"] = "1"

    # Calculate the mean of the ensemble as the main result
    dataset_mean = dataset.mean(dim="ensemble")

    # Specify attributes
    dataset_mean.xhat.attrs["long_name"] = "Posterior scaling factors"
    dataset_mean.xhat.attrs["units"] = "1"
    dataset_mean.lnxn.attrs["long_name"] = "Posterior log scaling factors"
    dataset_mean.lnxn.attrs["units"] = "1"
    dataset_mean.S_post.attrs["long_name"] = "Posterior error covariance matrix"
    dataset_mean.S_post.attrs["units"] = "1"
    dataset_mean.A.attrs["long_name"] = "Averaging kernel matrix"
    dataset_mean.A.attrs["units"] = "1"
    dataset_mean.Ja_normalized.attrs["long_name"] = "Normalized cost function Ja/n"
    dataset_mean.Ja_normalized.attrs["units"] = "1"
    dataset_mean.prior_err.attrs["long_name"] = "Prior error (Sa)"
    dataset_mean.prior_err.attrs["units"] = "1"
    dataset_mean.obs_err.attrs["long_name"] = "Observation error (So)"
    dataset_mean.obs_err.attrs["units"] = "ppb"
    dataset_mean.gamma.attrs["long_name"] = "Regularization parameter"
    dataset_mean.gamma.attrs["units"] = "1"
    dataset_mean.prior_err_bc.attrs["long_name"] = "Prior error for BC elements"
    dataset_mean.prior_err_bc.attrs["units"] = "ppb"
    dataset_mean.prior_err_oh.attrs["long_name"] = "Prior error for OH elements"
    dataset_mean.prior_err_oh.attrs["units"] = "1"
    dataset_mean.prior_err_buffer.attrs["long_name"] = "Prior error for buffer elements"
    dataset_mean.prior_err_buffer.attrs["units"] = "1"

    dataset.to_netcdf(
        results_save_path.replace(".nc", "_ensemble.nc"),
        encoding={v: {"zlib": True, "complevel": 1} for v in dataset.data_vars},
    )

    dataset_mean.to_netcdf(
        results_save_path,
        encoding={v: {"zlib": True, "complevel": 1} for v in dataset_mean.data_vars},
    )

    # make gridded posterior
    make_gridded_posterior(
        results_save_path.replace(".nc", "_ensemble.nc"),
        state_vector_filepath,
        "gridded_posterior_ln.nc",
    )


if __name__ == "__main__":
    config_path = sys.argv[1]
    state_vector_filepath = sys.argv[2]
    jacobian_sf = None if sys.argv[3] == "None" else sys.argv[3]

    config = load_config(config_path)
    lognormal_invert(config, state_vector_filepath, jacobian_sf)
