"""Render the SI with inline figures and computed Tables S3, S8 and S10."""
from pathlib import Path
import csv
import math
import sys

R = Path(__file__).resolve().parent
P = R/'persistence'

def build():
    s = (R/'supplement.html').read_text(encoding='utf8')
    for i in range(1,6):
        folder = R.parent/'Supplementary_Figures' if i <= 3 else P
        s = s.replace('{{S%d}}'%i,(folder/f'FigS{i}.svg').read_text(encoding='utf8'))
    with (R/'robustness/sigma50.csv').open(encoding='utf8') as f:
        estimates = {(float(r['beta']),float(r['D']),float(r['block']),int(r['T']),r['metric']):r
                     for r in csv.DictReader(f)}
    assert len(estimates)==96
    rows50 = []
    for k, r in sorted(estimates.items()):
        beta, D, block, T, metric = k
        if T!=500 or metric!='recovered':
            continue
        early = estimates[beta,D,block,100,metric]
        uninterrupted = estimates[beta,D,block,T,'uninterrupted']
        def show(row, field='sd50'):
            return f"{float(row[field]):.4f}"
        rows50.append(f'<tr><td>{beta}</td><td>{D}</td><td>{block:g}</td><td>{show(early)}</td>'
                      f'<td>{show(r)} ({show(r,"low")}–{show(r,"high")})</td>'
                      f'<td>{show(uninterrupted)}</td></tr>')
    assert len(rows50)==24
    s=s.replace('{{sigma_rows}}',''.join(rows50)).replace('{{S11}}',(R/'robustness/FigS11.svg').read_text(encoding='utf8'))
    with (R/'robustness/noise_origin.csv').open(encoding='utf8') as f:
        results={(r['site'],r['beta'],r['mode']):r for r in csv.DictReader(f)}
    assert len(results)==18
    origin_rows=[]
    for site,label in [('drive','Drive'),('voltage','ΔΨm'),('pH','ΔpH')]:
        for beta in ('1.05','1.15','1.35'):
            cells=[]
            for mode in ('shared','independent'):
                r=results[site,beta,mode]
                rate=float(r['sd_rate_mV_cycle'])
                factor=rate/float(r['sd_equiv_mV'])
                lo,hi=[float(r[k])*factor for k in ('low','high')]
                cells.append(f'<td>{rate:.4f} ({lo:.4f}–{hi:.4f})</td>')
            origin_rows.append(f'<tr><td>{label}</td><td>{beta}</td>'+''.join(cells)+'</tr>')
    svg=(R/'robustness/FigS12.svg').read_text(encoding='utf8')
    s=s.replace('{{origin_rows}}',''.join(origin_rows)).replace('{{S12}}',svg[svg.index('<svg'):])
    with (P/'repeat.csv').open() as f:
        data = list(csv.DictReader(f))
    assert len(data)==120
    assert all(float(r['early_minus_pre_mV'])*float(r['coarse_mV'])>0 for r in data)
    error = max(abs(float(r['early_minus_pre_mV'])-float(r['coarse_mV'])) for r in data)
    with (R/'mitosis/paired.csv').open() as f:
        paired=list(csv.DictReader(f))
    assert len(paired)==480
    rows=[]
    for width in (25,35,45):
        for load in ('nominal','reduced'):
            records=[q for q in paired if int(q['width'])==width and q['load']==load and q['solver']=='strict']
            assert [int(q['cycle']) for q in records]==list(range(1,41))
            v=[float(q['contrast_mV']) for q in records]
            if load=='reduced':
                baseline=[float(q['early_minus_pre_mV']) for q in data if int(q['width_mV'])==width]
                assert max(abs(x-y) for x,y in zip(v,baseline))<1e-7
            tail=v[20:]
            row=(f'<tr><td>{width}</td><td>{load.capitalize()}</td><td>{v[0]:+.3f}</td>'
                 f'<td>{sum(x>0 for x in tail)} of 20</td><td>{sum(tail)/20:+.3f}</td>'
                 f'<td>{min(tail):+.2f} to {max(tail):+.2f}</td></tr>')
            rows.append(row.replace('>-','>−'))
    return s.replace('{{rows}}','\n'.join(rows)).replace('{{bound}}',f'{(math.floor(1000*error)+1)/1000:.3f}')

def render(s, file, label):
    from playwright.sync_api import sync_playwright
    with sync_playwright() as pw:
        browser=pw.chromium.launch()
        page=browser.new_page()
        page.set_content(s,wait_until='load',timeout=90000)
        page.evaluate('document.fonts.ready')
        page.pdf(path=str(file),prefer_css_page_size=True,print_background=True,
                 display_header_footer=True,header_template='<div></div>',
                 footer_template='<div style="font:10px Arial;width:100%;text-align:center;color:#465862">Mitochondrial energetic hysteresis &nbsp; · &nbsp; '+label+' &nbsp; / &nbsp; <span class="pageNumber"></span></div>')
        browser.close()

if __name__=='__main__':
    target=Path(sys.argv[1]) if len(sys.argv)>1 else Path('Supplementary_Information.pdf')
    render(build(),target,'Supplementary Information')
