"""Offline reproducibility checks for the DR4 release. No archive calls."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.utils.dr4_validation import verify_scores


def require(ok, name):
    if not ok:
        raise ValueError(name)


def verify_summary(results, pairs):
    errors = verify_scores(results)
    require(max(errors.values()) < 1e-7, "profile score mismatch")
    cells = results["surface_2d_12cell_metadata"]
    y = np.array([v["obs_norm_ratio"] for v in cells])
    design = np.eye(4)[[v["gn_bin_idx"] for v in cells]]
    L = np.linalg.cholesky(results["surface_covariance"])
    x, z = np.linalg.solve(L,design), np.linalg.solve(L,y)
    fitted, residuals, rank, _ = np.linalg.lstsq(x,z,rcond=None)
    common = results["height_invariant"]
    require(rank==4 and len(y)-rank==common["df"],"height design")
    np.testing.assert_allclose(fitted,common["profile"])
    np.testing.assert_allclose([residuals.item(),stats.chi2.sf(residuals.item(),8)],
                               [common["chi2"],common["nominal_p"]])
    env = results["environment"]
    w = np.linalg.solve(env["covariance"], np.ones(3))
    common = env["common_contrast"]
    np.testing.assert_allclose([w @ env["obs_did_2_4_8_16kAU"]/w.sum(), 1/np.sqrt(w.sum())],
                               [common["estimate"], common["se"]])
    diagnostics = env["diagnostics"]
    cuts = diagnostics["speed_cuts"]
    np.testing.assert_allclose(cuts["5.0"]["contrasts"],env["obs_did_2_4_8_16kAU"],atol=1e-10)
    counts = np.array([cuts[k]["n"] for k in ("5.0","2.0","1.75","1.5","1.25")])
    require((np.diff(counts,axis=0)<=0).all(),"Non-nested speed cuts")
    for row in [*cuts.values(),*diagnostics["geometry"].values()]:
        require(row["se"]>0 and row["ci95"][0]<=row["estimate"]<=row["ci95"][1],"Invalid contrast summary")
    ids = pairs[["dr3_source_id1","dr3_source_id2"]]
    require(all(t.kind in "iu" for t in ids.dtypes) and ids.stack().is_unique, "invalid or repeated source")
    require((pairs.has_neighbor_100kAU <= pairs.has_neighbor_250kAU).all(), "non-nested neighbour flags")
    require(len(pairs) == results["sample"]["n_rv_confirmed_all"], "incorrect carrier")
    require((pairs.vt_any < 5).all() and (pairs.sig_any < .5).all(), "invalid velocity selection")
    battery = results["degroup_boost_battery"]
    for radius, key in [(100, "veto_6ch_degrouped_100kAU"), (250, "veto_6ch_degrouped_250kAU_jacobi")]:
        sub = pairs[~(pairs.flag_any_5ch_mult | pairs[f"has_neighbor_{radius}kAU"])]
        for cap in ([5., 1.5, 1.25] if radius==100 else [5.]):
            active = sub[sub.vt_any < cap]
            x = active.vt_any**2 - active.sig_any**2
            a, b = x[active.sep_AU < 1000], x[active.sep_AU >= 10000]
            ratio = np.sqrt(b.mean()/a.mean())
            row = battery[key] if cap==5 else results["endpoint_tests"][str(cap)]
            np.testing.assert_allclose(ratio, row["ratio"], rtol=1e-10)
            if cap==5:
                require((len(active),len(a),len(b))==(row["n_total"],row["n_in"],row["n_out"]), "wrong sample size")
            if radius==100 and cap==5:
                v = active.vt_any
                q = [.5,.8,.9,.95]
                ratios = v.loc[b.index].quantile(q)/v.loc[a.index].quantile(q)
                np.testing.assert_allclose([*ratios,ratio], results["distribution_observed"],rtol=1e-10)
            if radius==100:
                t, p = stats.ttest_ind(b, a, equal_var=False)
                endpoint = results["endpoint_tests"][str(cap)]
                np.testing.assert_allclose([t,p],[endpoint["welch_t"],endpoint["p_two_sided"]],rtol=1e-9)
            print(f"{radius} kAU, x < {cap:g}, N = {len(active)}, RMS ratio = {ratio:.6f}")
    print(f"{len(errors)} models, maximum reconstruction error = {max(errors.values()):.3g}")


def verify_framework(d,control):
    u = control["solar"]
    gt = 299792458*70000/3.085677581e22/2
    np.testing.assert_allclose(u*(2+16.03*u/np.sqrt(2)+u*u),233000**2/(8.2*3.085677581e19*gt),rtol=1e-10)
    np.testing.assert_allclose(control["planar_strata"],[.180,.161,.141,.117,.074],atol=.0005)
    selection = control["selection"]
    require(selection["overlap"]==0 and selection["unique_environment_stars"]==2*control["counts"][1],"source overlap")
    expected = {"newton","solar","planar","planar_plus_solar","quadrature"} | {
        law+"_"+host for law in ("newton_35","quadrature_5") for host in ("first","second","random")}
    require(set(control["models"])==expected,"missing control")
    env = d["environment"]
    obs = np.array([v["obs_norm_ratio"] for v in d["surface_2d_12cell_metadata"]])
    # Explicit contrasts cancel a profile common to all heights. This is
    # independent of the whitened least-squares projection in Step 040.
    contrast = np.kron([[1.,-1.,0.],[0.,-1.,1.]],np.eye(4))
    surface = np.asarray(d["surface_covariance"])
    def distance(x,c):
        y = np.linalg.solve(np.linalg.cholesky(c),x)
        return float(y.dot(y))
    for cap,values in control["cuts"].items():
        if cap=="change":
            continue
        w = np.linalg.solve(values["covariance"],np.ones(3))
        np.testing.assert_allclose(values["weights"],w/w.sum())
        np.testing.assert_allclose(values["estimate"],np.dot(w,values["contrasts"])/w.sum())
        if cap!="soft":
            np.testing.assert_allclose(values["contrasts"],env["diagnostics"]["speed_cuts"][cap]["contrasts"])
    change = control["cuts"]["change"]
    np.testing.assert_allclose(change["reference"]+change["remainder"],change["estimate"])
    np.testing.assert_allclose(control["cuts"]["5.0"]["estimate"]-control["cuts"]["1.5"]["estimate"],change["estimate"])
    for name,row in control["models"].items():
        r = obs-row["surface"]
        v = np.subtract(env["obs_did_2_4_8_16kAU"],row["env"]["5.0"])
        np.testing.assert_allclose(row["profile"],distance(r,surface)+distance(v,env["covariance"]))
        np.testing.assert_allclose(row["height8"],distance(np.einsum("ij,j->i",contrast,r),np.einsum("ij,jk,lk->il",contrast,surface,contrast)))
        np.testing.assert_allclose(row["speed"],distance(np.subtract(d["distribution_observed"],row["five"]),d["distribution_covariance"]))
        np.testing.assert_allclose(row["ratio"],row["five"][-1])
        for cap,vector in row["env"].items():
            np.testing.assert_allclose(row["cut_predictions"][cap],np.dot(control["cuts"][cap]["weights"],vector))
        require(all(0<=v<=1 for v in row["surviving"].values()),name)
    print("Solar closure, disk law, companion controls and independent height contrasts verified.")


def main():
    folder = ROOT / "validation"
    theory = ROOT / "data/theory"
    for entry in json.loads((theory/"MANIFEST.json").read_text())["files"]:
        payload = (theory/entry["filename"]).read_bytes()
        require(len(payload)==entry["bytes"] and hashlib.sha256(payload).hexdigest()==entry["sha256"],entry["filename"])
    hashes = json.loads((folder/"sha256.json").read_text())
    for filename, expected in hashes.items():
        require(hashlib.sha256((folder/filename).read_bytes()).hexdigest()==expected, f"checksum mismatch for {filename}")
    def load(n):
        return json.loads(next(folder.glob(f"step_{n:03}*.json")).read_text())
    verify_framework(load(38), load(40))
    if "--exports" in sys.argv:
        from bs4 import BeautifulSoup
        from scripts.utils.release_claims import export_errors, abstract, normalized
        import subprocess
        pdf = next(ROOT.glob("G35-TEP-DR4-*.pdf"))
        doc = pdf.with_suffix(".md")
        require((ROOT/"site/dist/index.html").is_file(),"Run the site build first")
        soup = BeautifulSoup(" ".join(p.read_text() for p in (ROOT/"site/components").glob("*.html")),"html.parser")
        errors = export_errors(ROOT, load(38), load(37), soup, doc.read_text())
        require(not errors, f"Stale claims in {errors}")
        for directory in ("site/public/docs","site/dist/public/docs","../manuscripts/pdfs"):
            copy = ROOT/directory/pdf.name
            if not directory.startswith("..") or copy.exists():
                require(copy.read_bytes()==pdf.read_bytes(),f"Stale PDF in {directory}")
        text = subprocess.check_output(["pdftotext","-layout",str(pdf),"-"],text=True)
        body = normalized(text.split("Abstract",1)[1].split("Keywords:",1)[0])
        require(body==normalized(" ".join(abstract(load(38),load(37)))),"Stale PDF abstract")
        require(all("Table "+t+"." in text for t in ("4.10c","4.11","4.12","4.13","4.14","4.15")),"Missing PDF tables")
        print("PDF copies, abstract, metadata and model tables verified.")
    verify_summary(load(38), pd.read_csv(folder/"step_038_endpoints.csv"))
    members = pd.read_csv(folder/"step_037_membership.csv")
    require(members.iloc[:,:2].stack().is_unique and members.partition.nunique()==4,"partition overlap")
    vsh = load(34)["clean_bright_qso_census"]["vector_spherical_harmonics"]
    coef = np.asarray(vsh["quadrupole_coefficients"])
    for level in (1,2):
        jk = vsh[f"quadrupole_jk_level_{level}"]
        dist = coef @ np.linalg.solve(jk["covariance"],coef)
        np.testing.assert_allclose([dist,stats.chi2.sf(dist,10)],[jk["chi2"],jk["nominal_p"]])
    forecast = load(37)["solar_system_orbital_absorption_injection_recovery"]
    objects = forecast["benchmark_tno_injections"]
    for tag, selected in [("combined",objects),("tno",[o for o in objects if o["a_au"]>=30])]:
        info = sum(o["n_visit_clusters"]*(o["post_6elem_refit_al_rms_mas"]/o["obs_al_rms_mas"]/
                    o["injected_naive_n2_m_s2"])**2 for o in selected)
        np.testing.assert_allclose(1.96/np.sqrt(info), forecast[tag+"_forecast_m_s2"],rtol=1e-10,atol=0)
    print("Checksums, partitions, spatial covariance and orbit forecasts verified.")


if __name__=="__main__":
    main()
