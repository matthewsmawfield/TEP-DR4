"""Additional DR4 endpoint and selection diagnostics, conditional on the observed catalogue."""
import healpy as hp
import numpy as np
from scipy import stats, spatial


def endpoint_tests(sample):
    """Welch tests compare second moments, not a gravity model. Jackknife equal-area sky regions."""
    results = {}
    for cap in (5., 1.5, 1.25):
        data = sample[sample.vt_any < cap]
        inner = data.sep_AU.to_numpy() < 1000
        outer = data.sep_AU.to_numpy() >= 10000
        x = (data.vt_any**2-data.sig_any**2).to_numpy()
        def ratio(keep):
            return float(np.sqrt(x[outer & keep].mean()/x[inner & keep].mean()))
        test = stats.ttest_ind(x[outer], x[inner], equal_var=False)
        result = dict(ratio=ratio(True), welch_t=float(test.statistic), p_two_sided=float(test.pvalue),
                      n_inner=int(inner.sum()), n_outer=int(outer.sum()), sky={})
        for nside in (1,2,4):
            pix = hp.ang2pix(nside, data.ra1.to_numpy(), data.dec1.to_numpy(), lonlat=True)
            n = hp.nside2npix(nside)
            values = np.array([ratio(pix!=j) for j in range(n)])
            result["sky"][str(n)] = dict(se=float(values.std()*np.sqrt(n-1)),
                minimum=float(values.min()), maximum=float(values.max()))
        results[str(cap)] = result
    return results


def rv_shuffle(parent, seed, draws=500):
    """Hold all pre-RV candidates and their circular speeds fixed. Randomize secondary RV locally."""
    ra, dec = np.deg2rad(parent.ra1.to_numpy()), np.deg2rad(parent.dec1.to_numpy())
    sky = np.column_stack((np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)))
    neighbours = spatial.cKDTree(sky).query(sky,k=min(102,len(parent)))[1][:,1:]
    rng = np.random.default_rng(seed)
    e1, e2 = parent.radial_velocity_error1.to_numpy(), parent.radial_velocity_error2.to_numpy()
    rv1, rv2 = parent.radial_velocity1.to_numpy(), parent.radial_velocity2.to_numpy()
    threshold = 2*parent.v_circ_any.to_numpy()
    def passed(index):
        return (np.abs(rv1-rv2[index]) < threshold) & (np.hypot(e1,e2[index]) < 1)
    ii = np.arange(len(parent))
    if np.any(neighbours == ii[:,None]):
        raise ValueError("Self match in RV shuffle")
    real = passed(ii)
    counts = np.zeros(len(parent), dtype=int)
    for _ in range(draws):
        counts += passed(neighbours[ii,rng.integers(neighbours.shape[1],size=len(parent))])
    masks = {"inner":parent.sep_AU<1000, "middle":parent.sep_AU.between(1000,10000,inclusive="left"),
             "outer":parent.sep_AU>=10000}
    masks.update({f"outer_{key}": masks["outer"] & z for key,z in
                  [("low",parent.abs_z_pc<100),("high",parent.abs_z_pc>150)]})
    return {k:dict(parent=int(m.sum()), passed=int(real[m].sum()), simulated_pass=float(counts[m].sum()/draws),
                   repeats=draws) for k,m in masks.items()}


def matched_balance(low, high):
    """Check balance on each logarithmic matching variable. Units are pooled standard deviations."""
    result = {}
    for name in ("dist_pc","sep_AU","mass_total_flame_any"):
        a,b = np.log(low[name].to_numpy()),np.log(high[name].to_numpy())
        result[name] = float((b.mean()-a.mean())/np.sqrt((a.var(ddof=1)+b.var(ddof=1))/2))
    return result


BASE_MODELS = ("newton_thermal", "newton_triples_20pct", "mond_efe_standard", "mond_efe_rar",
               "mond_efe_simple", "tep_constant_u0_0p35", "tep_3d_galactic_p50",
               "tep_3d_galactic_p67", "tep_3d_quadrature_oos")
MODEL_KEYS = set(BASE_MODELS) | {"solar_fixed", "solar_components", "density020",
              "density020_components", "quadrature_components"} | {
    f"{law}_mix{pct}" for law in ("newton","rar","simple","standard","quadrature")
    for pct in (5,10,20,30,35,40) if (law,pct)!=("newton",20)}


def verify_scores(summary):
    """Independent matrix reconstruction. Never assert that a particular theory wins."""
    def score(observed,predicted,cov):
        delta = np.subtract(observed,predicted)
        z = np.linalg.solve(np.linalg.cholesky(cov),delta)
        return float(np.dot(z,z))
    env = summary["environment"]
    surface = [row["obs_norm_ratio"] for row in summary["surface_2d_12cell_metadata"]]
    for mapping in (summary["joint_15bin_and_9bin_models"],summary["surface_2d_predictions"],env["models"]):
        if not MODEL_KEYS.issubset(mapping) or (mapping is not env["models"] and set(mapping)!=MODEL_KEYS):
            raise ValueError(f"Model set differs by {set(mapping)^MODEL_KEYS}")
    discrepancies = {}
    for name,row in summary["joint_15bin_and_9bin_models"].items():
        fraction = int(name.split("_mix")[1])/100 if "_mix" in name else (0.2 if name=="newton_triples_20pct" else 0.)
        if row["fraction"] != fraction:
            raise ValueError(f"Incorrect injected fraction for {name}")
        profile = row["profile"]
        one = score(profile["obs_rel"][:6],profile["pred_rel"][:6],profile["ratio_covariance"])
        two = score(surface,summary["surface_2d_predictions"][name],summary["surface_covariance"])
        three = score(env["obs_did_2_4_8_16kAU"],env["models"][name]["pred_did_2_4_8_16kAU"],env["covariance"])
        target = [row[k] for k in ("chi2_ch1_1d_6bin","chi2_ch1_2d_12bin","chi2_ch2_env_3bin",
                                    "chi2_9bin_total","chi2_15bin_2d_total","p_9bin","p_15bin")]
        measured = [one,two,three,one+three,two+three,stats.chi2.sf(one+three,9-row["k_joint"]),
                    stats.chi2.sf(two+three,15-row["k_joint"])]
        target.extend([row["distance5"], row["pred_outer_inner_ratio"], row["core_ratio"], *row["pred5"]])
        ratios = [row["absolute_outer"][k]/row["absolute_inner"][k]
                  for k in ("median","q80","q90","q95","rms_noise_corrected","core")]
        measured.extend([score(summary["distribution_observed"],row["pred5"],summary["distribution_covariance"]),
                         ratios[4], ratios[5], *ratios[:5]])
        if not np.isfinite(target+measured).all():
            raise ValueError(f"Nonfinite score in {name}")
        discrepancies[name] = float(np.max(np.abs(np.subtract(target,measured))))
    return discrepancies


def environmental_checks(frame, seed, draws):
    """Rebuild the disjoint contrasts for each cap and common-tangent-plane sensitivity."""
    z = frame.abs_z_pc.to_numpy()
    sep = frame.sep_AU.to_numpy()
    w = frame.sampling_weight.to_numpy(float)
    noise = frame.noise_to_vcirc.to_numpy()
    def run(v, cap):
        rng = np.random.default_rng(seed)
        estimates, counts = [], []
        for low, high in [(500,1000),(2000,4000),(4000,8000),(8000,16000)]:
            groups = []
            for height in (z<100,z>150):
                ix = np.flatnonzero(height & (sep>=low) & (sep<high) & (v<cap))
                counts.append(len(ix))
                q = v**2-noise**2
                samples = rng.choice(ix, (draws,len(ix)), replace=True)
                point = np.sqrt(np.average(q[ix],weights=w[ix]))
                boot = np.sqrt(np.average(q[samples],weights=w[samples],axis=1))
                groups.append(np.r_[point,boot])
            estimates.append(groups[1]-groups[0])
        delta = np.array(estimates[1:])-estimates[0]
        cov = np.cov(delta[:,1:])
        weights = np.linalg.solve(cov, np.ones(3))
        weights /= weights.sum()
        shift = np.einsum("i,ij->j", weights, delta)
        if not np.isfinite(shift).all():
            raise ValueError("Invalid bootstrap contrast")
        return dict(n=counts, contrasts=delta[:,0].tolist(),estimate=float(shift[0]),
                    se=float(shift[1:].std(ddof=1)),ci95=np.quantile(shift[1:],[.025,.975]).tolist())
    v = frame.v_tilde_uncorrected.to_numpy()
    cuts = {str(c):run(v,c) for c in (5.,2.,1.75,1.5,1.25)}
    vectors, radial, weights, rv = [], [], [], []
    for i in ("1","2"):
        col = lambda key: frame[key+i].to_numpy(float)
        a,b = np.deg2rad(col("ra")),np.deg2rad(col("dec"))
        radial.append(np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]))
        east = np.array([-np.sin(a),np.cos(a),np.zeros_like(a)])
        north = np.cross(radial[-1].T,east.T).T
        vectors.append((east*col("pmra")+north*col("pmdec"))*frame.dist_pc.to_numpy()*4.740470463533349e-3)
        good = np.isfinite(col("radial_velocity")) & (col("radial_velocity_error")>0)
        weights.append(np.where(good,1/np.maximum(col("radial_velocity_error"),.05)**2,0))
        rv.append(np.where(good,col("radial_velocity"),0))
    mid = radial[0]+radial[1]
    mid /= np.linalg.norm(mid,axis=0)
    dv = vectors[1]-vectors[0]
    dv -= mid*np.sum(dv*mid,axis=0)
    total = sum(weights)
    known = sum(r*w for r,w in zip(rv,weights))/np.maximum(total,1e-30)
    geom = {}
    for fallback in (-50.,0.,50.):
        speed = np.linalg.norm(dv+(radial[1]-radial[0])*np.where(total>0,known,fallback),axis=0)
        geom[str(fallback)] = run(speed/frame.v_circ_newton.to_numpy(),5.)
    return dict(speed_cuts=cuts,geometry=geom,missing_rv=int((total==0).sum()))


def common_profile(obs,cov):
    """Four free levels shared by all three height strata."""
    design = np.tile(np.eye(4),(3,1))
    a = np.linalg.solve(cov,design).T
    prediction = np.linalg.solve(a@design,a@obs)
    residual = obs-design@prediction
    chi = float(residual@np.linalg.solve(cov,residual))
    return dict(profile=prediction.tolist(),chi2=chi,df=8,nominal_p=float(stats.chi2.sf(chi,8)))
