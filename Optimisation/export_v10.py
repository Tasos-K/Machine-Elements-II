"""Export the selected design in the original MATLAB V10 report script."""
import hashlib
import math
from pathlib import Path
import re
from tempfile import NamedTemporaryFile


HERE = Path(__file__).resolve().parent
TEMPLATE = "Project___V10.m"
SHA256 = "90cb8e964b798baea68b04f888cf0091f818b9343df64d3495dea6d8d66dce7e"
NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"


def _template():
    # The bundled copy keeps this independent of edits to the Downloads file.
    for source in (HERE / TEMPLATE, HERE.parent / TEMPLATE):
        if source.is_file():
            data = source.read_bytes()
            if hashlib.sha256(data).hexdigest() != SHA256:
                raise ValueError(f"Expected the unmodified V10 template at {source}")
            return data.decode("utf-8")
    raise FileNotFoundError(TEMPLATE)


def _replace(source, key, values, *, robot=False):
    """Replace only the numeric literals in the specified V10 assignments."""
    if robot:
        pattern = rf"^([ \t]*robot\.{key}[ \t]*=[ \t]*){NUMBER}(?=[ \t]*;)"
    else:
        pattern = rf"('{key}'[ \t]*,[ \t]*){NUMBER}(?=[ \t]*,)"
    matches = list(re.finditer(pattern, source, flags=re.MULTILINE))
    if len(matches) != len(values):
        raise ValueError(f"Wrong number of assignments for {key}")
    for match, value in reversed(list(zip(matches, values))):
        if value is not None:
            # repr(float) produces a round-trip decimal literal for MATLAB.
            source = source[:match.end(1)] + repr(value) + source[match.end():]
    return source


def _render(x, periods, trims):
    x, periods, trims = (tuple(map(float, seq)) for seq in (x, periods, trims))
    if (len(x), len(periods), len(trims)) != (8, 4, 2):
        raise ValueError("Expected 8 dimensions, 4 periods and 2 trims")
    if not all(map(math.isfinite, x + periods + trims)):
        raise ValueError("All inputs must be finite")
    if min(x + periods) <= 0 or periods[0] != 1.0 or x[3] >= x[2]:
        raise ValueError("Require positive dimensions and periods, Wb < Lb and T1 = 1 s")

    source = _template().replace("\r\n","\n")
    for key, value in zip(("l2", "l3", "Lb", "Wb"), x[:4]):
        source = _replace(source, key, [value], robot=True)
    source = _replace(source, "h_c", x[4:6])
    source = _replace(source, "h_stair", x[6:])
    source = _replace(source, "T_c", [None, periods[1]])
    source = _replace(source, "T_stair", periods[2:])
    source = _replace(source, "dx_trim", trims)
    source = source.replace("squeeze(max(sqrt(mean(r.tau.^2, 3)), [], 2))",
                            "max(sqrt(trapz(r.t,r.tau.^2,3)/(r.t(end)-r.t(1))),[],2)")
    # Use the same half-open intervals in MATLAB and Python at contact switches.
    anchor = '            u_cyc     = phase_tot - m_cyc;'
    assert source.count(anchor)==1
    source = source.replace(anchor,anchor+"""
            if abs(u_cyc-u_lo) < 1e-13, u_cyc = u_lo; end
            if abs(u_cyc-u_hi) < 1e-13, u_cyc = u_hi; end""")
    # Share the MATLAB time grid with the independent plotting routine.
    helper = (HERE / "verify_v10.m").read_text(encoding="utf-8")
    source += "\n" + helper[helper.index("function t = gait_times("):]
    for old,new in [
        ("t_sim = 0 : prm.dt : (prm.n_cycles * T_c);",
         "t_sim = gait_times(T_c,prm.dt,prm.n_cycles,robot.crawl_tp(1:end-1));"),
        ("t_sim = 0 : dt : (n_cyc * T_stair);",
         "t_sim = gait_times(T_stair,dt,n_cyc,[0 u_lo u_hi]);"),
        ("squeeze(max(sqrt(mean(tau_m.^2, 3)), [], 2))",
         "max(sqrt(trapz(r.t,tau_m.^2,3)/(r.t(end)-r.t(1))),[],2)"),
        ("    dt_sim    = r.t(2) - r.t(1);\n    trail_pts = round(0.65 / dt_sim);\n", ""),
        ("min(N_tot, floor(t_anim / dt_sim) + 1)", "find(r.t <= max(t_anim,0),1,'last')"),
        ("max(1, k - trail_pts)", "find(r.t >= r.t(k)-0.65,1,'first')")]:
        if source.count(old)!=1:
            raise ValueError("Unexpected V10 time sampling: "+old)
        source = source.replace(old,new)
    idx = source.index("hdr2 = ")
    return source[:idx] + r"""
for idx = 1:n_act
    r = results{valid_c(idx)};
    rms_t = @(v) max(sqrt(trapz(r.t,v.^2,3)/(r.t(end)-r.t(1))),[],2);
    all_rms_rpm(:,idx) = rms_t(r.dq)*30/pi;
    all_rms_power(:,idx) = rms_t(r.tau.*r.dq);
    fprintf('%s   RMS    %.3f Nm    %.3f rpm    %.3f W\n', names_c{idx}, ...
        max(all_rms_tau(:,idx)),max(all_rms_rpm(:,idx)),max(all_rms_power(:,idx)))
end

""" + source[idx:]


def export_v10(x, periods, trims, fast=False):
    """Write Project_optimized.m (or Project_fast.m) next to this module and return its Path.

    x = (l2, l3, Lb, Wb, h1, h2, h3, h4) in m, periods = (1, T2, T3, T4)
    in seconds, trims = (dx_trim1, dx_trim2) in m with the V10 signs.
    """
    data = _render(x, periods, trims).encode("utf-8")
    target = HERE / ("Project_fast.m" if fast else "Project_optimized.m")
    if target.is_symlink():
        raise ValueError("Refusing to overwrite a symbolic link")
    temp = None
    try:
        with NamedTemporaryFile(dir=HERE, prefix="v10_", suffix=".tmp", delete=False) as out:
            temp = Path(out.name)
            out.write(data)
        temp.replace(target)
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)
    return target
