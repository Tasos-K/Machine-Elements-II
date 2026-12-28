"""Joint peaks and time RMS, comparisons and autonomous SVG graphics."""
import csv
from math import atan2, degrees
from geometry import HERE, worst
from model import X0
from periods import read

CASES = ('Επίπεδο 0°', 'Ράμπα 15°', '1 σκαλοπάτι', '4 σκαλοπάτια', 'Ανύψωση κορμού')
JOINT = {'roll': 'στροφή ισχίου', 'pitch': 'ανύψωση ισχίου', 'knee': 'γόνατο'}
LEG = {'RL': 'πίσω αριστερά', 'RR': 'πίσω δεξιά', 'FL': 'εμπρός αριστερά',
       'FR': 'εμπρός δεξιά', 'all': 'κάθε πόδι'}
AXES = ('roll', 'pitch', 'knee')


def f(value, digits=2):
    return f'{value:.{digits}f}'.replace('.', ',')


def peak(row, key='torque'):
    return max(row[key])


def drive(row):
    info = row['peaks']['torque']
    return JOINT[info['joint']] + ' · ' + LEG[info['leg']]


def export_csv(groups, x):
    with (HERE/'peaks.csv').open('w', encoding='utf-8-sig', newline='') as fp:
        w = csv.writer(fp, delimiter=';')
        w.writerow(['design', 'case', 'l2_m', 'l3_m', 'Lb_m', 'Wb_m', 'height_m',
                    'period_s', 'trim_m', 'joint', 'abs_torque_Nm', 'abs_power_W',
                    'abs_speed_rpm', 'min_Fz_N', 'edge_m', 'duration_s', 'h0_m',
                    'hf_m', 'planar_max_Fz_N', 'planar_abs_torque_Nm', 'planar_abs_power_W',
                    'planar_abs_speed_rpm', 'v10_abs_torque_Nm', 'v10_abs_power_W', 'v10_abs_speed_rpm',
                    'torque_rms_Nm','rpm_rms','power_rms_W'])
        for label, rows in groups.items():
            original = label == 'initial'
            geom = X0 if original else x
            for i, z in enumerate(rows):
                lift = i == 4
                dims = [.40, .40, None, None] if original and lift else geom[:4]
                trim = (-.00128, -.00529)[i] if original and i < 2 else z.get('trim')
                for j, axis in enumerate(AXES):
                    models = [z.get('planar', z if original and lift else {}), z.get('v10', {})]
                    extra = [m[key][j] if key in m else None for m in models
                             for key in ('torque', 'power', 'rpm')]
                    w.writerow([label, z['name'], *dims, None if lift else geom[i+4],
                                None if lift else z['period'], trim, axis, z['torque'][j],
                                z['power'][j], z['rpm'][j], z['minFz'], z.get('corner'),
                                z['period'] if lift else None, z.get('h0'), z.get('hf'),
                                z.get('maxFz'), *extra, z['torque_rms'][j], z['rpm_rms'][j], z['power_rms'][j]])


def table(rows, old, scale):
    body = []
    for i, row in enumerate(rows):
        before, now = peak(old[i]), peak(row)
        body.append(f"""<tr><th scope="row">{CASES[i]}</th>
        <td>{f(row['period'],3)}</td>
        <td class="chart" aria-label="Αρχική ροπή {f(before)} N·m">
          <div style="width:{100*before/scale:.3f}%"></div>
          <div style="width:{100*now/scale:.3f}%"></div></td>
        <td><b>{f(now)}</b></td><td>{f(peak(row,'power'))}</td>
        <td>{f(peak(row,'rpm'))}</td><td class="axis">{drive(row)}</td></tr>""")
    return f"""<div class="scroll"><table><thead><tr>
    <th>Κίνηση</th><th>T (s)</th><th class="chart">Σύγκριση ροπής</th>
    <th>τ (N·m)</th><th>P (W)</th><th>n (rpm)</th><th class="axis">Θέση μέγιστης ροπής</th>
    </tr></thead><tbody>{''.join(body)}</tbody></table></div>"""


STYLE = """
*{box-sizing:border-box}
body{margin:0 auto;max-width:1080px;color:#162f43;background:#eff3f5;
font:16px/1.38 Calibri,Arial,sans-serif;font-variant-numeric:tabular-nums}
main{background:white;padding:32px 5%;margin:24px auto}
header{display:flex;justify-content:space-between;align-items:center;
border-bottom:2px solid #18384b;padding-bottom:8px;font-size:15px}
header b{letter-spacing:.11em}
h1{font-size:clamp(24px,4vw,36px);line-height:1.13;margin:22px 0 10px;letter-spacing:-.7px}
h2{font-size:21px;margin:21px 0 8px;line-height:1.2}
p{margin:8px 0 12px}.lead{font-size:20px}
em{font-style:normal;color:#006e65;font-weight:bold}
.dims{display:grid;grid-template-columns:repeat(4,1fr);gap:2px}
.dims div{padding:9px 13px;background:#eef4f6;font-size:21px}
.dims span{display:block;font-size:15px}
small,.note{font-size:15px;color:#465f71}
.scroll{overflow-x:auto}table{border-collapse:collapse;width:100%;white-space:nowrap;line-height:1.2}
td,th{text-align:right;padding:7px;border-bottom:1px solid #d5dfe2}
th:first-child,.axis{text-align:left}
thead th{color:#405a6b;font-size:14px;background:#f4f7f8}
.axis{padding-left:16px;font-size:15px}
tbody tr:last-child{background:#edf7f5}
.chart{width:20%;text-align:left}
.chart div{height:5px;margin:3px 0;background:#b8c7d0}
.chart div+div{background:#007469}
.ref{padding:9px 14px;background:#e8f5f2;border-left:3px solid #007469}
.warn{padding:9px 14px;background:#fff5e8;border-left:3px solid #ae662b}
details{margin:15px 0}summary{cursor:pointer;font-weight:bold;padding-bottom:6px}
footer{border-top:1px solid #d5dfe2;margin-top:18px;padding-top:9px}
@media(max-width:820px){.dims{grid-template-columns:repeat(2,1fr)}
main{margin:0;padding:16px}.chart{display:none}td,th{padding:7px 5px}}
@media print{@page{size:A4;margin:10mm}body,main{margin:0;padding:0;background:white;
font-size:10pt;print-color-adjust:exact}h1{font-size:19pt;margin-top:10px}
h2{margin:10px 0 5px;font-size:12pt}.lead{font-size:12pt}.dims div{padding:4px 8px;font-size:12pt}
td,th{padding:4px}.scroll{overflow:visible}details{display:none}.note,.axis,small,thead th,.dims span{font-size:9pt}
p{margin:5px 0 7px}.chart{width:15%}.ref,.warn{padding:6px 9px}table{break-inside:avoid}}
"""


def lift_models(r):
    row = r['rows'][4]
    if 'planar' not in row or 'v10' not in row:
        return ''
    spans = []
    for key, label in [('planar', 'Επίπεδο μοντέλο'), ('v10', 'Τρισδιάστατο V10')]:
        case = row[key]
        spans.append(f"<b>{label}</b> {f(peak(case))} N·m, {f(peak(case,'power'))} W "
                     f"και {f(peak(case,'rpm'))} rpm")
    return (f'<p class="note">Ανύψωση σε {f(row["period"],3)} s. ' + '. '.join(spans) +
            '. Σε κάθε μέγεθος κρατήθηκε η μεγαλύτερη από τις δύο τιμές.</p>')


def lift_chart(r):
    """Plot peak joint power versus duration, re-evaluating the two models."""
    from lift import evaluate_lift
    from math import floor, ceil
    row=r['rows'][4]
    limit=r['limits']['power']
    center=round(row['period']*1000)
    left=50*floor((min(600,r['liftPlanarMin']*1000,center))/50)
    right=50*ceil((center+46)/50)
    ticks=max(1,round((right-left)/60))
    times=sorted(set(range(left,right+1,ticks))|{center,center-1,right})
    vals=[evaluate_lift(r['x'],ms/1000,4*ms,row['h0']) for ms in times]
    series=[[peak(o[k],'power') for o in vals] for k in ('planar','v10')]
    low=5*floor((min(limit,*map(min,series))-1)/5)
    high=5*ceil((max(limit,*map(max,series))+1)/5)
    xx=lambda ms:65+695*(ms-left)/(right-left)
    yy=lambda p:255-199*(p-low)/(high-low)
    lines=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 890 312" width="100%" role="img" aria-label="Μέγιστη ισχύς άρθρωσης σε σχέση με τη διάρκεια ανύψωσης">',
        '<rect width="890" height="312" fill="white"/><g fill="#162f43" font-family="Calibri,Arial,sans-serif" font-size="15">',
        '<text x="12" y="24" font-weight="bold">Μέγιστη ισχύς ανά άρθρωση (W)</text>',
        '<text x="420" y="302" text-anchor="middle">Διάρκεια ανύψωσης (ms)</text>']
    for p in range(low,high+1,max(5,5*ceil((high-low)/35))):
        y=yy(p)
        lines.append(f'<path d="M65 {y}h695" stroke="#d4dfe3"/><text x="55" y="{y+5}" text-anchor="end">{p}</text>')
    for ms in range(left,right+1,10*max(1,ceil((right-left)/120))):
        x=xx(ms)
        lines.append(f'<path d="M{x} 56V255" stroke="#e1e7eb"/><text x="{x}" y="276" text-anchor="middle">{ms}</text>')
    lines.append(f'<path d="M65 {yy(limit)}h695" stroke="#aa561b" stroke-dasharray="6 4" stroke-width="2"/><text x="768" y="{yy(limit)+5}" fill="#9d490d">Όριο {f(limit)} W</text>')
    for label,series_y,col,legend_x in zip(('Επίπεδο μοντέλο','V10'),series,('#4677b7','#007469'),(428,644)):
        pts=' '.join(f'{xx(ms):.3f},{yy(p):.3f}' for ms,p in zip(times,series_y))
        lines.append(f'<path d="M{legend_x} 19h27" stroke="{col}" stroke-width="3"/><text x="{legend_x+35}" y="24">{label}</text><polyline fill="none" stroke="{col}" stroke-width="2.7" points="{pts}"/>')
        for ms,p in zip(times,series_y):
            lines.append(f'<circle cx="{xx(ms)}" cy="{yy(p)}" r="4" fill="transparent"><title>{label} · {ms} ms · {f(p)} W</title></circle>')
    y=yy(series[1][times.index(center)])
    x=xx(center)
    lines.append(f'<path d="M{x} 54V255" stroke="#162f43" stroke-dasharray="3 4"/><text x="{x}" y="48" text-anchor="middle" font-weight="bold">{center} ms</text><circle cx="{x}" cy="{y}" r="5" fill="#007469" stroke="white" stroke-width="1.5"/></g></svg>')
    return ''.join(lines)

def rms_summary(rows):
    names=('torque_rms','torque','rpm_rms','rpm','power_rms','power')
    body=[]
    for i,z in enumerate(rows,1):
        nums=''.join(f'<td>{f(peak(z,key),3)}</td>' for key in names)
        body.append(f'<tr><th scope="row">{CASES[i]}</th><td>{f(z["period"],3)}</td>{nums}</tr>')
    return """<div class="scroll"><table><thead><tr><th>Κίνηση</th><th>T (s)</th>
    <th>τ RMS (N·m)</th><th>|τ| max</th><th>n RMS (rpm)</th><th>|n| max</th>
    <th>P RMS (W)</th><th>|P| max</th></tr></thead><tbody>"""+''.join(body)+'</tbody></table></div>'

def publish(r):
    old = read('initial.json')['rows']
    keep, fast, x = r['preserved'], r['fast'], r['x']
    groups = {'initial': old, 'geometry': r['nominal'], 'preserved': keep, 'fast': fast}
    if not all(len(rows) == 5 for rows in groups.values()):
        raise ValueError('Expected four gait cases and a lift in every design.')
    export_csv(groups, x)
    scale = max(worst(rows) for rows in groups.values())
    labels = ('Μηρός', 'Κνήμη', 'Μήκος κορμού', 'Πλάτος κορμού') + CASES[:4]
    dims = ''.join(f'<div><span>{label}</span><small>{v0*1000:.0f} → </small><b>{v*1000:.0f}</b></div>'
                   for label, v0, v in zip(labels, X0, x))
    angle = degrees(atan2(x[3], x[2]))
    limits, ref = r['limits'], r['reference']
    edge = min(z['corner'] for z in keep[2:4]+fast[2:4])
    change = (worst(keep)/worst(old)-1)*100
    plus = worst(fast)-worst(keep)
    lift = keep[4]
    critical = max(range(5), key=lambda i: peak(keep[i]))
    tplanar = r.get('liftPlanarMin')
    short = (f'Αν ληφθεί υπόψη μόνο το επίπεδο μοντέλο με τους ίδιους περιορισμούς ισχύος, στροφών '
             f'και μη αρνητικής αντίδρασης, η ελάχιστη διάρκεια ανύψωσης που βρέθηκε είναι {f(tplanar,3)} s.'
             if tplanar is not None else '')
    if r.get('enforceBoth'):
        ref_text = (f"Λαμβάνοντας υπόψη και το επίπεδο του V10, τα όρια γίνονται "
                    f"{f(limits['power'])} W και {f(limits['rpm'])} rpm.")
    else:
        ref_text = "Τα όρια ισχύουν για τη ράμπα, τα σκαλοπάτια και την ανύψωση."
    alt=r.get('liftAlternative')
    compare=''
    if alt:
        other=alt['kept']
        compare=(f"<p>Αν η εκκίνηση γίνει από {other['h0']*1000:.0f} mm, η αντίστοιχη διάρκεια "
                 f"γίνεται {f(other['period'],3)} s για το ίδιο τελικό ύψος. "
                 f"Στα {lift['h0']*1000:.0f} mm η βάση του κορμού ξεκινά στο επίπεδο του δαπέδου. "
                 "Το φορτίο παραλαμβάνουν εξαρχής τα τέσσερα πόδια.</p>")
    chart=lift_chart(r)
    prev=r['liftPreviousMs']
    (HERE/'lift_power.svg').write_text(chart.replace('width="100%"','width="890" height="312"',1),encoding='utf-8')
    page = f"""<!doctype html><html lang="el"><head><meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <title>Ørsted · Βάδιση και ανύψωση κορμού</title><style>{STYLE}</style></head>
    <body><main><header><b>ØRSTED</b><span>Στοιχεία Μηχανών ΙΙ</span></header>
    <h1>Βάδιση και ανύψωση κορμού</h1>
    <p class="lead">Μέγιστη ροπή άρθρωσης <b>{f(worst(old))} → <em>{f(worst(keep))} N·m</em></b>
    ({'+' if change>0 else ''}{f(change)}%). {CASES[critical]} · {drive(keep[critical])}.</p>
    <h2>Κοινές διαστάσεις και ύψη βάδισης (mm)</h2>
    <div class="dims">{dims}</div>
    <p class="note">Η πρώτη σειρά συγκρίνει τις αρχικές διαστάσεις του V10 με τις τελικές.
    Η δεύτερη δίνει τα ύψη ανά διαδρομή. Η διαγώνιος του κορμού σχηματίζει γωνία {f(angle)}° με τον διαμήκη άξονα.</p>
    <p><b>Ανύψωση από {lift['h0']*1000:.0f} σε {lift['hf']*1000:.0f} mm</b> με πολυώνυμο 5ου βαθμού
    και τα τέσσερα πέλματα ακίνητα. Η αυτοτελής μελέτη της ανύψωσης είχε
    μηρό και κνήμη 400 mm, ύψη 70 και 500 mm και διάρκεια 0,600 s.</p>
    <h2>Όρια στροφών και ισχύος</h2>
    <p class="ref">Τα όρια του Πίνακα 6.1 προκύπτουν από την οριζόντια βάδιση του ποδιού 1 με τις νέες διαστάσεις.
    {ref_text} Η ξεχωριστή επίλυση των τεσσάρων ποδιών σε οριζόντιο επίπεδο χρησιμοποιείται για την επιλογή των διαστάσεων.</p>
    <p>Για τις στροφές ισχύουν όρια {f(limits['rpm'],3)} rpm κατά μέτρο και {f(limits['rpm_rms'],3)} rpm RMS.
    Για την ισχύ τα αντίστοιχα όρια είναι {f(limits['power'],3)} W και {f(limits['power_rms'],3)} W RMS.</p>
    <h2>Περίοδοι και φορτία στις αρθρώσεις</h2>
    {rms_summary(keep[1:])}
    <p class="note">Η πρώτη στήλη κάθε ζεύγους δίνει την ενεργό τιμή και η δεύτερη τη μέγιστη απόλυτη τιμή στην ίδια μονάδα.</p>
    <h2>Διατήρηση της μέγιστης ροπής της πρώτης φάσης</h2>
    <p class="note">Οι γκρίζες γραμμές δείχνουν τις αρχικές ροπές και οι <em>πράσινες</em> τις τελικές.
    Τα μέγιστα είναι απόλυτα και υπολογίζονται χωριστά. Το T δηλώνει περίοδο βάδισης ή διάρκεια ανύψωσης.</p>
    {table(keep,old,scale)}
    {lift_models(r)}
    <h2>Μέγιστη ισχύς κατά την ανύψωση</h2>
    {chart}
    <p>Τη διάρκεια της ανύψωσης καθορίζει η ενεργός ισχύς στο γόνατο. Στα {f(prev['period'],3)} s η ενεργός ισχύς φτάνει τα {f(peak(prev,'power_rms'),3)} W.
    Στα {f(lift['period'],3)} s απαιτούνται {f(peak(lift,'power_rms'),3)} W με όριο {f(limits['power_rms'],3)} W.</p>
    {compare}
    <p>Στο επίπεδο μοντέλο η αντίδραση ανά πέλμα κυμαίνεται από {f(lift['planar']['minFz'])} έως {f(lift['planar']['maxFz'])} N. Στο V10 το ελάχιστο είναι {f(lift['v10']['minFz'])} N.</p>
    <h2>Ταχύτερη λύση εντός των ορίων ισχύος και στροφών</h2>
    {table(fast,old,scale)}
    <p>Μέγιστη ροπή <b>{f(worst(fast))} N·m</b> ({'+' if plus>0 else ''}{f(plus)} N·m).
    {short}</p>
    <p class="warn">Η ελάχιστη απόσταση άξονα κνήμης από ακμή είναι <b>{f(edge*1000)} mm</b>.
    Ο έλεγχος δεν περιλαμβάνει το πάχος της κνήμης, το περίγραμμα του πέλματος και τις ανοχές συναρμολόγησης.</p>
    <details><summary>Αρχικά δεδομένα των δύο μοντέλων</summary>{table(old,old,scale)}</details>
    <details><summary>Νέα γεωμετρία με τους αρχικούς χρόνους</summary>{table(r['nominal'],old,scale)}</details>
    <footer class="note">Η αναζήτηση έγινε αριθμητικά, χωρίς εγγύηση ολικού ελαχίστου.
    Οι τιμές αναφέρονται στις αρθρώσεις.</footer>
    </main></body></html>"""
    (HERE/'results.html').write_text(page, encoding='utf-8')
    print('Geometry [m]:', x)
    print('Flat limits [W, rpm, W RMS, rpm RMS]:', peak(ref,'power'), peak(ref,'rpm'), peak(ref,'power_rms'), peak(ref,'rpm_rms'))
    for key, rows in groups.items():
        print(key, '[s]', [m['period'] for m in rows], 'max [N m]', round(worst(rows),6))
    print(HERE/'results.html')
