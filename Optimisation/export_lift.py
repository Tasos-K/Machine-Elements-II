"""Produce a standalone lift script from the supplied vaggelis.m."""
import math
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

HERE = Path(__file__).resolve().parent


def _render_lift(x, h0, hf, T):
    """x starts with [thigh, shank]. Distances in m and duration in s."""
    l2, l3, h0, hf, T = map(float, (x[0], x[1], h0, hf, T))
    if not all(math.isfinite(v) and v > 0 for v in (l2, l3, h0, hf, T)):
        raise ValueError("Lift parameters must be finite and positive.")
    if not abs(l2-l3) < h0 < hf < l2+l3:
        raise ValueError("Unreachable or singular lift.")

    code = (HERE / 'vaggelis.m').read_text(encoding='utf-8-sig')

    def replace_one(pattern, repl):
        nonlocal code
        code, count = re.subn(pattern, lambda _: repl, code, flags=re.MULTILINE)
        if count != 1:
            raise ValueError("Unexpected vaggelis.m template at " + pattern)

    for name, value in (('l_knimis',l3), ('l_miros',l2), ('T',T),
                        ('xs',0.), ('xf',0.), ('ys',h0), ('yf',hf)):
        replace_one(r'^' + name + r'\s*=\s*[^;\n]+;', f'{name} = {value!r};')
    replace_one(r'^t = linspace[^\n]+', 't = linspace(0,T,ceil(T*4000)+1);')
    replace_one(r'^for i\s*=\s*1\s*:\s*N\s*$', 'for i = round(linspace(1,numel(t),N))')
    replace_one(r'^    ylim\([^\n]+', '    ylim([-0.30 max(0.60, yf+0.05)])')
    replace_one(r'^A = \(b\.[\s\S]*?^th3 = alpha \+ acos\(A\);',
                """assert(all(b > abs(r2-r3) & b < r2+r3),'Unreachable or singular posture.')
A = (b.^2 - r2^2 + r3^2)./(2 * b * r3);
D = (b.^2 + r2^2 - r3^2)./(2 * b * r2);
S = sqrt(max(0,1 - A.^2));

th2 = alpha - atan2((r3/r2)*S,D);
th3 = alpha + atan2(S,A);""")

    code += r"""

%% Μέγιστες και ενεργές τιμές στις αρθρώσεις

nA = omega2*30/pi;
nB = (omega3 - omega2)*30/pi;
PA = MA.*omega2;
PB = MB.*(omega3 - omega2);

fprintf('\n%-12s %12s %12s %12s\n','Άρθρωση','|M| [Nm]','|n| [rpm]','|P| [W]')
fprintf('%-12s %12.4f %12.4f %12.4f\n','Ισχίο',max(abs(MA)),max(abs(nA)),max(abs(PA)))
fprintf('%-12s %12.4f %12.4f %12.4f\n','Γόνατο',max(abs(MB)),max(abs(nB)),max(abs(PB)))
rms_t = @(v) sqrt(trapz(t,v.^2)/T);
fprintf('\n%-12s %12s %12s %12s\n','Άρθρωση','M_rms [Nm]','n_rms [rpm]','P_rms [W]')
fprintf('%-12s %12.4f %12.4f %12.4f\n','Ισχίο',rms_t(MA),rms_t(nA),rms_t(PA))
fprintf('%-12s %12.4f %12.4f %12.4f\n','Γόνατο',rms_t(MB),rms_t(nB),rms_t(PB))
fprintf('\nT = %.4f s, Vmin = %.4f N, Vmax = %.4f N\n',T,min(V_1d),max(V_1d))
"""
    return code


def export_lift(x, h0, hf, T, fast=False):
    """Write the selected MATLAB lift script and return its path."""
    code = _render_lift(x, h0, hf, T)
    target = HERE / ('vaggelis_fast.m' if fast else 'vaggelis_optimized.m')
    if target.is_symlink():
        raise ValueError("Refusing to overwrite a symbolic link")
    temp = None
    try:
        with NamedTemporaryFile(dir=HERE, prefix='lift_', suffix='.tmp', delete=False,
                                mode='w', encoding='utf-8', newline='\n') as f:
            temp = Path(f.name)
            f.write(code)
        temp.replace(target)
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)
    return target
