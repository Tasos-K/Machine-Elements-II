"""Self-contained comparison sheet. No server, JavaScript or remote assets."""
import csv
from math import degrees,atan2
from periods import read
from geometry import HERE,worst
from model import X0

CASES=['Επίπεδο 0°','Ράμπα 15°','1 σκαλοπάτι','4 σκαλοπάτια']
JOINT={'roll':'στροφή ισχίου','pitch':'ανύψωση ισχίου','knee':'γόνατο'}
LEG={'RL':'πίσω αριστερά','RR':'πίσω δεξιά','FL':'εμπρός αριστερά','FR':'εμπρός δεξιά'}
def f(x,n=2):
    return f'{x:.{n}f}'.replace('.',',')
def peak(row,key='torque'):
    return max(row[key])
def show_table(rows,old):
    body=''
    for i,r in enumerate(rows):
        p=r['peaks']['torque']
        bar=peak(r)*100/worst(old)
        grey=peak(old[i])*100/worst(old)
        body+=f"""<tr><th>{CASES[i]}</th><td>{f(r['period'],3)}</td>
        <td class="meter"><div style="width:{grey:.4f}%"></div><div style="width:{bar:.4f}%"></div></td>
        <td><b>{f(peak(r))}</b></td><td>{f(peak(r,'power'))}</td><td>{f(peak(r,'rpm'))}</td>
        <td class="axis">{JOINT[p['joint']]} · {LEG[p['leg']]}</td></tr>"""
    return f"""<div class="scroll"><table><thead><tr><th>Διαδρομή</th><th>T (s)</th>
      <th class="meter">Ροπή</th><th>N·m</th><th>W</th><th>rpm</th><th class="axis">Μέγιστη ροπή</th></tr></thead>
      <tbody>{body}</tbody></table></div>"""
def publish(r):
    old=read('initial.json')['rows']
    keep,fast=r['preserved'],r['fast']
    groups={'initial':old,'geometry':r['nominal'],'preserved':keep,'fast':fast}
    with (HERE/'peaks.csv').open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp,delimiter=';')
        w.writerow(['design','case','l2_m','l3_m','Lb_m','Wb_m','height_m','period_s','trim_m',
                    'joint','abs_torque_Nm','abs_power_W','abs_speed_rpm','min_Fz_N','edge_m'])
        for label,rows in groups.items():
            x=X0 if label=='initial' else r['x']
            for i,z in enumerate(rows):
                for j,axis in enumerate(('roll','pitch','knee')):
                    w.writerow([label,z['name'],*x[:4],x[i+4],z['period'],
                                [-.00128,-.00529,None,None][i] if label=='initial' else z['trim'],
                                axis,z['torque'][j],z['power'][j],z['rpm'][j],z['minFz'],z['corner']])
    x=r['x']
    labels=['Μηρός','Κνήμη','Μήκος κορμού','Πλάτος κορμού']+CASES
    dims=''.join(f'<div><span>{label}</span><small>{v0*1000:.0f} → </small><b>{v*1000:.0f}</b></div>'
                 for label,v0,v in zip(labels,X0,x))
    a=degrees(atan2(x[3],x[2]))
    limits=r['limits']
    edge=min(z['corner'] for z in keep[2:])
    ref=r['reference']
    delta=(1-worst(keep)/worst(old))*100
    plus=worst(fast)-worst(keep)
    html=f"""<!doctype html><html lang="el"><meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <title>Ørsted · Γεωμετρία και περίοδοι βάδισης</title>
    <style>
    *{{box-sizing:border-box}} body{{margin:0 auto;max-width:1070px;color:#152f43;background:#f0f3f5;
    font:16px/1.42 Calibri,Arial,sans-serif;font-variant-numeric:tabular-nums}}
    main{{background:white;padding:36px 5%;margin:22px auto}}header{{display:flex;align-items:center;
    justify-content:space-between;border-bottom:2px solid #18384b;padding-bottom:8px;font-size:15px}}
    h1{{font-size:clamp(24px,4vw,36px);line-height:1.13;margin:24px 0 12px;letter-spacing:-.7px}}
    h2{{font-size:21px;margin:26px 0 8px;line-height:1.18}}p{{margin:8px 0 14px}}.big{{font-size:21px}}
    em{{font-style:normal;color:#007469;font-weight:bold}}.dims{{display:grid;grid-template-columns:repeat(4,1fr);
    gap:2px;margin-top:12px}}.dims div{{padding:10px 14px;background:#eef4f6;font-size:21px}}
    .dims span{{display:block;font-size:15px}}small,.note{{font-size:15px;color:#486172}}
    .scroll{{overflow-x:auto}}table{{border-collapse:collapse;width:100%;white-space:nowrap;line-height:1.2}}
    td,th{{text-align:right;padding:8px 7px;border-bottom:1px solid #d5dfe2}}
    th:first-child,.axis{{text-align:left}}thead th{{color:#405a6b;font-size:14px;background:#f4f7f8}}
    .axis{{padding-left:19px;font-size:15px}}.meter{{width:22%;text-align:left}}
    .meter div{{height:6px;margin:3px 0;background:#b8c7d0}}.meter div+div{{background:#007469}}
    .ref{{background:#e8f5f2;padding:10px 15px;border-left:4px solid #007469}}
    .warn{{border-left:4px solid #ae662b;background:#fff5e8;padding:10px 15px}}
    details{{margin:18px 0}}summary{{cursor:pointer;font-weight:bold}}footer{{border-top:1px solid #d5dfe2;
    margin-top:25px;padding-top:10px}}@media(max-width:750px){{.dims{{grid-template-columns:repeat(2,1fr)}}
    main{{margin:0;padding:16px}}.axis,.meter{{display:none}}td,th{{padding:8px 5px}}}}
    @media print{{@page{{size:A4;margin:10mm}}body,main{{margin:0;padding:0;background:white;font-size:10pt;
    print-color-adjust:exact}}h1{{font-size:20pt}}h2{{margin:13px 0 6px;font-size:13pt}}.dims div{{padding:5px}}
    td,th{{padding:5px}}.scroll{{overflow:visible}}details{{display:none}}.note,.axis,small{{font-size:10pt}}}}
    </style><main><header><b>ØRSTED</b><span>Στοιχεία Μηχανών ΙΙ</span></header>
    <h1>Γεωμετρία και περίοδοι βάδισης</h1>
    <p class="big">Η μέγιστη ροπή μειώνεται από {f(worst(old))} σε <em>{f(worst(keep))} N·m</em>
    ({f(delta)}%).</p>
    <h2>Διαστάσεις και ύψη ανά διαδρομή</h2>
    <div class="dims">{dims}</div>
    <p class="note">Αρχική → τελική τιμή σε mm. Στη δεύτερη σειρά φαίνεται η παράμετρος ύψους κάθε διαδρομής.
    Η γωνία της διαγωνίου του κορμού με τον διαμήκη άξονα είναι {f(a)}°.</p>
    <div class="ref">Με τη νέα γεωμετρία το <b>crawling</b> δίνει
    <b>{f(peak(ref,'power'))} W</b> και <b>{f(peak(ref,'rpm'))} rpm</b>.
    Τα όρια που εφαρμόστηκαν στις τρεις υπόλοιπες διαδρομές είναι {f(limits['power'])} W και {f(limits['rpm'])} rpm.
    Το V10 έχει δικό του μοντέλο επίπεδης βάδισης.</div>
    <h2>Διατήρηση της μέγιστης ροπής της πρώτης φάσης</h2>
    <p class="note">Οι γκρίζες γραμμές δείχνουν τη ροπή του αρχικού V10 και οι <em>πράσινες</em> τη νέα.
    Κάθε στήλη δίνει ανεξάρτητο μέγιστο απόλυτης τιμής στους 12 επενεργητές.</p>
    {show_table(keep,old)}
    <h2>Ταχύτερη βάδιση εντός των ορίων ισχύος και στροφών</h2>
    <p>Η συντόμευση των περιόδων αυξάνει τη μέγιστη ροπή κατά {f(plus)} N·m.</p>
    {show_table(fast,old)}
    <p class="warn">Η μικρότερη απόσταση άξονα κνήμης από ακμή είναι <b>{f(edge*1000)} mm</b>.
    Ο έλεγχος δεν περιλαμβάνει το πάχος της κνήμης, το πραγματικό περίγραμμα του πέλματος και τις ανοχές συναρμολόγησης.</p>
    <details><summary>Αρχική γεωμετρία και αρχικές περίοδοι</summary>{show_table(old,old)}</details>
    <details><summary>Νέα γεωμετρία με τις αρχικές περιόδους</summary>{show_table(r['nominal'],old)}</details>
    <footer class="note">V10 · μ = 0,80 · Ονομαστικό χρονικό βήμα 1 ms με πρόσθετο έλεγχο στα όρια των φάσεων.
    Αριθμητική αναζήτηση χωρίς εγγύηση ολικού ελαχίστου.</footer></main></html>"""
    (HERE/'results.html').write_text(html,encoding='utf-8')
    print('Geometry [m]:',x)
    print('Reference crawling [W, rpm]:',peak(ref,'power'),peak(ref,'rpm'))
    for key,rows in groups.items():
        print(key,'[s]',[m['period'] for m in rows], 'max [N m]',round(worst(rows),6))
    print(HERE/'results.html')
