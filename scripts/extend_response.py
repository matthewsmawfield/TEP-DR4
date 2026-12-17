"""Rebuild the additional dimensionless force tables using the adjacent Paper 0 solver."""
import sys
import json
import hashlib
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root.parent / "TEP/scripts/steps"))
import step_56_embedded_two_branch as single
import step_59_two_center as pair


def checked(module, solution, u):
    residual = module.residual(solution, u, "two_branch")[2:-2, 2:-2]
    error = float(np.linalg.norm(residual))
    if not error < 1e-8:
        raise ArithmeticError((u,error))
    return error


def table(u):
    psi = single.solve_embedded(u, "two_branch")
    err = checked(single, psi, u)
    _, (x, a) = single.extract_profiles(psi)
    rows = []
    for d in (.5,.75,1.,1.5,2.,3.,4.,5.,6.):
        ab = pair.src_rho((-d/2, d/2))
        b = pair.src_rho((d/2,))
        linear = pair.direct_force(pair.solve_linear(ab,0.),b,0.)
        both = pair.solve_with(ab,u,"two_branch")
        err = max(err,checked(pair.m,both,u))
        one = pair.solve_with(b,u,"two_branch")
        err = max(err,checked(pair.m,one,u))
        if pair.m.STARVE or pair.m.KPHI_C:
            raise ValueError("Requires constant matter source")
        force = pair.direct_force(both-one,b,u)/linear
        if not np.isfinite(force) or force<=0:
            raise ValueError((u,d,force))
        rows.append([d,force])
    return dict(perp=[x.tolist(), (a*x*x).tolist()], pair=rows, max_interior_residual=err)


if __name__=="__main__":
    folder = root / "data/theory"
    for arg in sys.argv[1:] or ["0.02","0.075","0.4"]:
        value=float(arg)
        result=table(value)
        result['u']=value
        result['solver_sha256']={Path(m.__file__).name:hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest()
                                 for m in (single,pair)}
        (folder/f"response_{value}.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
