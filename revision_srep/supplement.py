"""Render the SI with the current five SVG figures and computed Table S3."""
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
    with (P/'repeat.csv').open() as f:
        data = list(csv.DictReader(f))
    assert len(data)==120
    assert all(float(r['early_minus_pre_mV'])*float(r['coarse_mV'])>0 for r in data)
    error = max(abs(float(r['early_minus_pre_mV'])-float(r['coarse_mV'])) for r in data)
    rows=[]
    for w in (25,35,45):
        sel = [r for r in data if int(r['width_mV'])==w]
        assert [int(r['cycle']) for r in sel]==list(range(1,41))
        vals = [float(r['early_minus_pre_mV']) for r in sel]
        tail = vals[20:]
        row = (f'<tr><td>{w}</td><td>{vals[0]:+.2f}</td><td>{sum(v>0 for v in tail)} of 20</td>'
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
