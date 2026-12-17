"""Frozen Paper 0 and 13 predictions, companion survival and height-only contrasts."""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from scripts.steps import step_031_embedded_response_forward as s31
from scripts.steps import step_032_environmental_forward_control as s32
from scripts.steps import step_035_multimodel_dr4_validation as s35
from scripts.steps import step_036_deep_dr4_apxp_multiplicity_and_z_test as s36
from scripts.steps import step_038_uniform_g_degrouping_and_2d_test as s38

RHO = s32.galactic_baryonic_density
RHO_ANCHOR = RHO(np.linspace(0.,45.,400)).mean()
GT = 299792458.*70000./3.085677581e22/2
K = 16.03
GOBS = 233000.**2/(8.2*3.085677581e19)
SOLAR = brentq(lambda u:u*(K*u/np.sqrt(2)+u*u+2)-GOBS/GT,0,1)
CAPS = (5.,2.,1.75,1.5,1.25)


def planar(z):
    # Paper 0 Step 67 calibrates the mean density in the first stratum.
    return .18*np.sqrt(RHO(z)/RHO_ANCHOR)


def field(carrier,z,law,response,calibration):
    if law=="newton":
        return lambda c,r:np.ones_like(r)
    if law=="quadrature":
        u = s38.u_eff_quadrature(z,calibration,s32)
        scale = s31.rstar_au(carrier["m1"]+carrier["m2"])
        return lambda c,r:np.sqrt(1+2*response.y_oriented_screened_vector(r/scale,u))
    u = {"solar":np.full_like(z,SOLAR),"planar":planar(z),
         "planar_plus_solar":np.hypot(planar(z),SOLAR)}[law]
    a,b = carrier["m1"],carrier["m2"]
    ra,rb = s31.rstar_au(a),s31.rstar_au(b)
    def boost(c,r):
        y = response.y_oriented_screened_vector
        return np.sqrt(1+2*(a*y(r/ra,u)+b*y(r/rb,u))/(a+b))
    return boost


class DrawStats:
    """Track conditional mass below each cap before marginalizing over carriers."""
    def __init__(self,car):
        self.noise2 = car["sig_vt"]**2
        self.count = np.zeros((len(CAPS),len(self.noise2)))
        self.sums = np.zeros_like(self.count)
        self.survive = np.zeros_like(self.noise2)
        self.injected = np.zeros_like(self.noise2)
        self.flagged = np.zeros_like(self.noise2)

    def __call__(self,v,keep,injected,flagged):
        self.injected += injected
        self.survive += injected & keep
        self.flagged += flagged
        x = v*v-self.noise2
        for j,cap in enumerate(CAPS):
            mask = keep & (v<cap)
            self.count[j] += mask
            self.sums[j] += np.where(mask,x,0.)

    def rms(self,j,mask,w):
        # Primary catalogue already conditions on acceptance below 5.
        weights = w[mask]/self.count[0,mask]
        return np.sqrt(np.sum(weights*self.sums[j,mask])/np.sum(weights*self.count[j,mask]))


def contrasts(frame,stats):
    s,z,w = (frame[k].to_numpy() for k in ("sep_AU","abs_z_pc","sampling_weight"))
    result = {}
    for j,cap in enumerate(CAPS):
        diff = []
        for a in (500,2000,4000,8000):
            ix = (s>=a)&(s<2*a)
            diff.append(stats.rms(j,ix&(z>150),w)-stats.rms(j,ix&(z<100),w))
        result[str(cap)] = (np.array(diff[1:])-diff[0]).tolist()
    return result


def height_only(obs,pred,cov):
    """GLS residual after removing one unconstrained profile common to all strata."""
    L = np.linalg.cholesky(cov)
    design = np.linalg.solve(L,np.tile(np.eye(4),(3,1)))
    y = np.linalg.solve(L,np.subtract(obs,pred))
    coef = np.linalg.lstsq(design,y,rcond=None)[0]
    return float(np.sum((y-design@coef)**2))


def paired_caps(e,seed,n_boot=4000):
    """Use identical resampled stars across caps, including the shared reference."""
    rng = np.random.default_rng(seed)
    v = e.v_tilde_uncorrected.to_numpy()
    w = e.sampling_weight.to_numpy()
    x = v*v-e.noise_to_vcirc.to_numpy()**2
    s,z = e.sep_AU.to_numpy(),e.abs_z_pc.to_numpy()
    soft = w*np.clip(1-e.R_chance_align.to_numpy(),0,1)
    groups = []
    for a in (500,2000,4000,8000):
        pair = []
        for height in (z<100,z>150):
            idx = np.flatnonzero((s>=a)&(s<2*a)&height)
            take = np.vstack([idx,rng.choice(idx,(n_boot,len(idx)))])
            rms = []
            for cap,weight in [(cap,w) for cap in CAPS]+[(5.,soft)]:
                u = weight[take]*(v[take]<cap)
                rms.append(np.sqrt((x[take]*u).sum(axis=1)/u.sum(axis=1)))
            pair.append(np.array(rms))
        groups.append(pair[1]-pair[0])
    diffs = np.array(groups[1:])-groups[0]
    data = {}
    draws = {}
    for j,key in enumerate([str(cap) for cap in CAPS]+["soft"]):
        cube = diffs[:,j]
        cov = np.cov(cube[:,1:])
        weights = np.linalg.solve(cov,np.ones(3))
        weights /= weights.sum()
        shift = np.einsum("i,ij->j",weights,cube)
        draws[key] = shift
        data[key] = dict(estimate=float(shift[0]),se=float(np.std(shift[1:],ddof=1)),
                         contrasts=cube[:,0].tolist(),weights=weights.tolist(),covariance=cov.tolist())
    delta = draws["5.0"]-draws["1.5"]
    # The same reference contrast enters every bin with a minus sign.
    reference = groups[0][3]-groups[0][0]
    data["change"] = dict(reference=float(reference[0]),reference_se=float(reference[1:].std(ddof=1)),
                          remainder=float(delta[0]-reference[0]),
                          remainder_se=float((delta-reference)[1:].std(ddof=1)),estimate=float(delta[0]),se=float(delta[1:].std(ddof=1)),
                          ci95=np.quantile(delta[1:],[.025,.975]).tolist())
    return data


def empirical_controls(c,e):
    # Verify source disjointness after DR3->DR4 neighbourhood rescue as well.
    stars = set(c.dr3_source_id1)|set(c.dr3_source_id2)
    ids = e[["dr4_source_id1","dr4_source_id2"]].to_numpy(dtype=np.int64).ravel()
    if len(set(ids))!=len(ids) or stars.intersection(ids):
        raise ValueError("Duplicate or overlapping DR4 identifiers")
    x = c.vt_any**2-c.sig_any**2
    w = np.clip(1-c.R_chance_align,0,1)
    def ratio(cap):
        v = c.vt_any<cap
        def mean(mask):
            return np.average(x[mask&v],weights=w[mask&v])
        return float(np.sqrt(mean(c.sep_AU>=10000)/mean(c.sep_AU<1000)))
    return dict(unique_environment_stars=len(set(ids)),overlap=0,
                soft_ratio=ratio(5.),soft_core=ratio(1.5),
                nonuniform_parent=int((~c.is_uniform_g14p5_parent).sum()))


def main():
    out = ROOT/"results/outputs"
    d = json.loads(next(out.glob("step_038*.json")).read_text())
    cal = d["out_of_sample_quadrature_calibration"]["u_rho_cv_mean"]
    full,_ = s38.uniform_sample(s36)
    c = full[~full.flag_any_6ch_100kAU].reset_index(drop=True)
    ids = set(zip(c.dr3_source_id1,c.dr3_source_id2))
    car = s38.uniform_carrier(c,s35)
    seed = s38.RANDOM_SEED
    tpl = s35.build_orbital_templates(250000,seed=seed+302)
    resp = s31.EmbeddedResponse()
    e,ec = s35.compute_strictly_disjoint_env_channel(ids,s31,s32,tpl,resp,n_boot=3000,return_design=True)
    obs,_,_,cells,refs,_ = s38.compute_2d_gn_z_surface_and_cov(c,np.random.default_rng(seed),n_boot=10)
    np.testing.assert_allclose(obs,[r["obs_norm_ratio"] for r in d["surface_2d_12cell_metadata"]])
    env = d["environment"]
    diag = env["diagnostics"]["speed_cuts"]
    cov = np.asarray(d["surface_covariance"])
    W = np.array(env["common_contrast"]["weights"])
    result = dict(solar=SOLAR,solar_baryonic_fraction=1-2*SOLAR*GT/GOBS,
                  planar_47=float(planar(47.)),planar_strata=[float(.18*np.sqrt(
                      RHO(np.linspace(a,b,400)).mean()/RHO_ANCHOR)) for a,b in
                      zip([0,45,95,158,270],[45,95,158,270,700])],
                  counts=[len(c),len(e)],models={})
    np.testing.assert_allclose(SOLAR,s38.U_KIN_FLOOR,atol=1e-7)
    if len(c)!=6228 or len(e)!=4608:
        raise ValueError("Unexpected carrier sizes")
    result["selection"] = empirical_controls(c,e)
    result["cuts"] = paired_caps(e,seed+955)
    for cap,original in diag.items():
        np.testing.assert_allclose(result["cuts"][cap]["contrasts"],original["contrasts"])
    print(result["selection"],result["cuts"]["change"],flush=True)
    designs = [(law,0.,"first") for law in ("newton","solar","planar","planar_plus_solar","quadrature")]
    designs += [(law,f,host) for law,f in (("newton",.35),("quadrature",.05)) for host in ("first","random","second")]
    for law,f,host in designs:
        name = law if not f else f"{law}_{int(f*100)}_{host}"
        tr = DrawStats(car)
        sim = s35.simulate_full_model(car,tpl,field(car,car["z_pc"],law,resp,cal),
            s35.SEP_EDGES,s35.GN_EDGES,n_real=1024,triple_frac=f,seed=seed+600,trace=tr,host=host)
        et = DrawStats(ec)
        s35.simulate_full_model(ec,tpl,field(ec,e.abs_z_pc.to_numpy(),law,resp,cal),
            s35.SEP_EDGES,s35.GN_EDGES,n_real=512,triple_frac=f,seed=s35.RANDOM_SEED+901,
            require_rv=False,moments_only=True,trace=et,host=host)
        envpred = contrasts(e,et)
        surface_score,pred = s38.score_model_on_2d_surface(sim["pair_mean_x2"],obs,np.linalg.inv(cov),cells,refs)
        delta = np.subtract(env["obs_did_2_4_8_16kAU"],envpred["5.0"])
        distance = surface_score+float(delta@np.linalg.solve(env["covariance"],delta))
        five = np.array([sim["five_ratios"][k] for k in s35.STAT_NAMES])
        residual = np.subtract(d["distribution_observed"],five)
        speed = float(residual@np.linalg.solve(d["distribution_covariance"],residual))
        regions = {"inner":car["sep"]<1000,"outer":car["sep"]>=10000}
        row = dict(profile=distance,height8=height_only(obs,pred,cov),speed=speed,
                   ratio=sim["outer_inner_ratio"],five=five.tolist(),surface=pred.tolist(),
                   env=envpred,common5=float(W@envpred["5.0"]),
                   surviving={k:float(np.mean(tr.survive[m]/tr.count[0,m])) for k,m in regions.items()},
                   tail=sim["absolute_outer"]["tail"],core=sim["outer_inner_ratio_v1p5"])
        row["cut_predictions"] = {cap:float(np.dot(result["cuts"][cap]["weights"],values))
                                  for cap,values in envpred.items()}
        key = {"solar":"solar_components","newton":"newton_thermal","quadrature":"tep_3d_quadrature_oos",
               "newton_35_first":"newton_mix35","quadrature_5_first":"quadrature_mix5"}.get(name)
        if key:
            ref = d["joint_15bin_and_9bin_models"][key]
            np.testing.assert_allclose([distance,speed],[ref["chi2_15bin_2d_total"],ref["distance5"]],rtol=1e-6)
        result["models"][name]=row
        print(name,distance,speed,row["height8"],row["surviving"],flush=True)
    (out/"step_040_framework_controls.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
