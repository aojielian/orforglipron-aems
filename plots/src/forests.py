"""Rebuild the four interval-plot supplements from frozen aggregate TSVs.

Python 3.9+, standard library. Run with python3 src/forests.py or call
build(root) with an output directory containing the frozen data/ subdirectory.
The row index in an SVG id counts the original header as row 1. Plot coordinates
use source estimates, never the rounded labels. S6 uses a vertical log scale.
"""
import csv
import math
from pathlib import Path
from xml.sax.saxutils import escape
from xml.etree import ElementTree as ET

INK, MID, GRID, TEAL, PURPLE, SHADE = (
    '#162F44', '#466073', '#D6E1E6', '#006C70', '#5D488A', '#EFF5F5')
EVENTS = ('NAUSEA', 'CONSTIPATION')
COMPARATORS = ('semaglutide', 'tirzepatide')
COLORS = (TEAL, PURPLE)
WIDTH = 1270
NS = '{http://www.w3.org/2000/svg}'


def rows(root, name):
    with (root / 'data' / (name + '.tsv')).open(encoding='utf-8-sig', newline='') as f:
        return [dict(r, _row=i) for i, r in enumerate(csv.DictReader(f, delimiter='\t'), 2)]


def counts(r, prefix=''):
    return tuple(int(r[prefix + 'selected_' + arm + '_n']) for arm in ('target', 'comparator'))


def check_against_main(root, row, prefix=''):
    # Cross-check identical reporter-by-quarter analyses using a separate source.
    ref, = (r for r in rows(root, 'Fig3_data')
            if r['comparison'] == row['comparator'].lower() and r['pt'] == row['event']
            and r['population'] == row.get('population', 'original_spontaneous_ps')
            and r['estimation_plan'] == 'reporter_quarter')
    assert counts(ref) == counts(row, prefix)
    for key in ('ror_mh', 'ci_low', 'ci_high'):
        assert math.isclose(float(row[prefix + key]), float(ref[key]), rel_tol=1e-12)


class Scale:
    def __init__(self, lo, hi, start, end):
        assert 0 < lo < 1 < hi and start != end
        self.lo, self.hi, self.start, self.end = lo, hi, start, end

    def __call__(self, val):
        assert self.lo <= val <= self.hi
        return self.start + (self.end - self.start) * math.log(val/self.lo) / math.log(self.hi/self.lo)


class Plot:
    def __init__(self, root, number, height, title, description, keys, count):
        self.root, self.num, self.n = root, number, count
        self.source = f'FigS{number}_data'
        data = rows(root, self.source)
        self.lookup = {tuple(r[k] for k in keys): r for r in data}
        self.keys = keys
        assert len(data) == len(self.lookup) == count
        self.audit = []
        self.s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="174mm" height="{height*174/WIDTH:.4f}mm" viewBox="0 0 {WIDTH} {height}">',
                  f'<title>{escape(title)}</title>', f'<desc>{escape(description)}</desc>',
                  '<rect width="100%" height="100%" fill="white"/>']

    def text(self, x, y, value, size=21, bold=False, color=INK, anchor='start'):
        self.s.append(f'<text x="{x:.4f}" y="{y:.4f}" font-family="Arial, Liberation Sans, sans-serif" '
                      f'font-size="{size}" font-weight="{700 if bold else 400}" fill="{color}" '
                      f'text-anchor="{anchor}" style="font-variant-numeric:tabular-nums">{escape(str(value))}</text>')

    def line(self, x, y, u, v, color=GRID, w=1.4, dash=False):
        d = ' stroke-dasharray="6 5"' if dash else ''
        self.s.append(f'<line x1="{x:.4f}" y1="{y:.4f}" x2="{u:.4f}" y2="{v:.4f}" stroke="{color}" stroke-width="{w}"{d}/>')

    def shade(self, y, h, left=14):
        self.s.append(f'<rect x="{left}" y="{y}" width="{1256-left}" height="{h}" fill="{SHADE}"/>')

    def heading(self, x, y, panel, name):
        self.text(x, y, panel, 27, True, TEAL)
        self.text(x+34, y, name, 23, True)

    def axis(self, sc, top, bottom, ticks, labels=True):
        for t in ticks:
            x = sc(t)
            self.line(x, top, x, bottom, MID if t == 1 else GRID, 1.9 if t == 1 else 1.2, t == 1)
            if labels:
                self.text(x, bottom+28, t, 21, False, MID, 'middle')

    def symbol(self, x, y, kind, color, radius=6):
        hollow = kind.startswith('open')
        fill, edge, width = ('white', color, 2.6) if hollow else (color, 'white', 1.1)
        style = f'fill="{fill}" stroke="{edge}" stroke-width="{width}"'
        if kind.endswith('circle'):
            self.s.append(f'<circle cx="{x:.4f}" cy="{y:.4f}" r="{radius}" {style}/>')
        elif kind.endswith('square'):
            q = radius - .6
            self.s.append(f'<rect x="{x-q:.4f}" y="{y-q:.4f}" width="{2*q}" height="{2*q}" {style}/>')
        else:
            assert kind == 'open diamond'
            points = ' '.join(f'{u:.4f},{v:.4f}' for u,v in ((x-radius,y),(x,y-radius),(x+radius,y),(x,y+radius)))
            self.s.append(f'<polygon points="{points}" {style}/>')

    def draw(self, row, panel, sc, fixed, color, marker, right=None, role='estimate', radius=6):
        prefix = 'reference_' if role == 'reference' else ''
        field = prefix + ('ror' if self.num == 2 else 'ror_mh')
        raw = [row[k] for k in (field, prefix+'ci_low', prefix+'ci_high')]
        effect, low, high = map(float, raw)
        assert 0 < low <= effect <= high
        label = f'{effect:.2f} ({low:.2f}–{high:.2f})' if right is not None else ''
        if self.num != 2:
            assert row['status'].lower() == 'estimable'
            sparse = int(min(int(row[prefix + 'both_arm_' + arm + '_events'])
                             for arm in ('target', 'comparator')) < 5)
            if prefix:
                assert not sparse
            else:
                assert sparse == int(row['sparse'])
        else:
            sparse = int(row['sparse'])
            assert sparse == 0
        assert marker.startswith('open') == (sparse == 1 or role == 'reference')
        gid = f"s{self.num}_r{row['_row']}_{role}"
        self.s.append(f'<g id="{gid}">')
        l, m, h = map(sc, (low, effect, high))
        vertical = self.num == 6
        if vertical:
            self.line(fixed, l, fixed, h, color, 3)
            for pos in (l, h):
                self.line(fixed-8, pos, fixed+8, pos, color, 2.5)
            self.symbol(fixed, m, marker, color, radius)
        else:
            self.line(l, fixed, h, fixed, color, 3.2)
            for pos in (l, h):
                self.line(pos, fixed-5.5, pos, fixed+5.5, color, 2.2)
            self.symbol(m, fixed, marker, color, radius)
            self.text(right, fixed+7, label, 21, False, MID if prefix else INK, 'end')
        self.s.append('</g>')
        n, c = counts(row, prefix) if self.num != 2 else (int(row['n_target']), int(row['n_background']))
        self.audit.append(dict(svg_id=gid, source=self.source+'.tsv', source_row=row['_row'],
                               key='|'.join(f'{k}={row[k]}' for k in self.keys), panel=panel, role=role,
                               effect_field=field, ror=raw[0], ci_low=raw[1], ci_high=raw[2],
                               display=label, sparse=sparse, marker=marker, orientation='y' if vertical else 'x',
                               scale_min=sc.lo, scale_max=sc.hi, start=sc.start, end=sc.end, fixed=fixed,
                               selected_target_n=n, selected_comparator_n=c,
                               model=row.get('model', 'crude' if self.num == 2 else 'RQ'),
                               ci_contains_1=int(low <= 1 <= high)))

    def save(self):
        self.s.append('</svg>')
        roles = ('reference','restricted') if self.num == 5 else ('estimate',)
        expected = {(i,role) for i in range(2, self.n+2) for role in roles}
        assert len(self.audit) == len(expected)
        assert {(r['source_row'],r['role']) for r in self.audit} == expected
        assert sum(q['sparse'] for q in self.audit) == (2 if self.num in (6,7) else 0)
        svg = self.root / 'figures' / f'Fig_S{self.num}.svg'
        svg.write_text('\n'.join(self.s)+'\n', encoding='utf-8')
        # Re-read the vector elements and recover their original values from geometry.
        doc = ET.parse(svg)
        for q in self.audit:
            g, = doc.findall(f".//{NS}g[@id=\"{q['svg_id']}\"]")
            axis = q['orientation']
            fixed_axis = 'y' if axis == 'x' else 'x'
            assert g[0].tag == NS+'line' and all(float(g[0].get(fixed_axis+k)) == q['fixed'] for k in '12')
            marker = g[3]
            if marker.tag == NS+'circle':
                mid = float(marker.get('c'+axis))
            elif marker.tag == NS+'rect':
                mid = float(marker.get('x')) + float(marker.get('width'))/2
            else:
                mid = sum(float(p.split(',')[0]) for p in marker.get('points').split())/4
            assert (marker.get('fill')=='white') == q['marker'].startswith('open')
            for val, pos in zip(('ci_low','ror','ci_high'), (float(g[0].get(axis+'1')),mid,float(g[0].get(axis+'2')))):
                frac = (pos-q['start'])/(q['end']-q['start'])
                recovered = q['scale_min'] * (q['scale_max']/q['scale_min'])**frac
                assert 0 <= frac <= 1 and math.isclose(recovered, float(q[val]), rel_tol=1e-6)
            if q['display']:
                assert g[4].text == q['display']
            q['source_and_geometry_check'] = 'PASS'
        with (self.root/'qa'/f'Fig_S{self.num}_values.tsv').open('w',encoding='utf-8',newline='') as f:
            out = csv.DictWriter(f, fieldnames=list(self.audit[0]), delimiter='\t', lineterminator='\n')
            out.writeheader()
            out.writerows(self.audit)


def s2(root):
    p = Plot(root, 2, 957, 'Orforglipron reporting odds by report definition',
             'Four symptoms across seven eligibility definitions versus the eligible background without orforglipron. '
             'Shaded rows separate the two quarters of first FDA receipt.', ('pt','plot_key'), 28)
    labels = [('primary','Spontaneous, PS'), ('all_types','All report types, PS'),
              ('ps_ss','Spontaneous, PS or SS'), ('sole_suspect','Sole suspect molecule'),
              ('us','US occurrence'), ('q2','First receipt in Q2'), ('q3','First receipt in Q3')]
    terms = ('Nausea','Vomiting','Diarrhoea','Constipation')
    for band, top in enumerate((57, 481)):
        p.text(16, top-17, 'Report definition', 22, True)
        p.shade(top+5*46, 92)
        p.line(14, top, 1256, top, INK, 2)
        p.line(14, top+5*46, 1256, top+5*46)
        p.line(14, top+7*46, 1256, top+7*46)
        for j, (_,name) in enumerate(labels):
            p.text(16, top+30+46*j, name)
        for col, x in enumerate((260,766)):
            i = band*2+col
            panel, term = 'abcd'[i], terms[i]
            p.s.append(f'<g id="panel_{panel}">')
            p.heading(x+15, top-17, panel, term.replace('Diarrhoea','Diarrhea'))
            p.text(x+488, top-17, 'ROR (95% CI)', 21, True, INK, 'end')
            sc = Scale(.85,16,x,x+267)
            p.axis(sc, top, top+322, [1,2,4,8,16])
            for j,(key,_) in enumerate(labels):
                row = p.lookup[term,key]
                a,b,c,d = [int(row[k]) for k in 'abcd']
                assert row['comparison'] == 'background' and row['zero_cell'] == '0'
                assert a+b == int(row['n_target']) and c+d == int(row['n_background']) == int(row['n_comparator'])
                # Check the frozen six-significant-digit values against their 2x2 counts.
                r = a*d/(b*c)
                h = math.exp(1.959963984540054 * math.sqrt(sum(1/z for z in (a,b,c,d))))
                assert all(math.isclose(float(row[k]), z, rel_tol=5e-6) for k,z in
                           zip(('ror','ci_low','ci_high'), (r,r/h,r*h)))
                p.draw(row, panel, sc, top+23+46*j, (TEAL,'#28638F','#28638F',PURPLE)[i],
                       'circle', x+488, radius=5.7)
            p.s.append('</g>')
    p.text(635, 866, 'Reporting odds ratio (log scale)', 21, False, MID, 'middle')
    p.line(14, 888, 1256, 888)
    p.text(16, 925, 'PS, primary suspect. SS, secondary suspect. Q2, April–June 2026. Q3, July–September 2026.', 21, False, MID)
    p.save()


def s5(root):
    p = Plot(root, 5, 935, 'Orforglipron reporting odds before and after separate restrictions',
             'The upper block restricts both arms to US occurrence. The lower block restricts only '
             'semaglutide by formulation, worldwide. Open diamonds are the corresponding baselines.',
             ('analysis_id','event'), 16)
    p.text(16, 40, 'Indication', 22, True)
    p.text(235, 40, 'Comparator', 22, True)
    p.line(14, 57, 1256, 57, INK, 2)
    for block, top in enumerate((119, 492)):
        p.text(16, top-19, ('US occurrence in both groups', 'Semaglutide formulation in worldwide reports')[block], 23, True)
        for j in (1,3):
            p.shade(top+78*j,78,220)
        for j in (0,2,4):
            p.line(14, top+78*j, 1256, top+78*j)
        for j in range(4):
            y = top + j*78 + 46
            if j%2 == 0:
                p.text(16, y+39, ('All indications' if j == 0 else 'Weight management'))
            label = (('Semaglutide','Tirzepatide'),('Oral evidence','Injectable evidence'))[block][j%2]
            p.text(235,y,label)
    for i,x in enumerate((436,854)):
        panel = 'ab'[i]
        p.s.append(f'<g id="panel_{panel}">')
        p.heading(x+20, 40, panel, EVENTS[i].title())
        p.text(x+400, 40, 'ROR (95% CI)', 21, True, INK, 'end')
        sc = Scale(.88,3.45,x,x+217)
        for block, top in enumerate((119,492)):
            p.axis(sc, top, top+312, [1,1.5,2,3], block==1)
            for j in range(4):
                scope = 'WM' if j>=2 else 'ALL'
                suffix = (('SEMA','TIRZ'),('ORAL','INJECTABLE'))[block][j%2]
                key = ('US' if block==0 else 'ROUTE') + '_' + scope + '_' + suffix
                row = p.lookup[key, EVENTS[i]]
                assert row['comparator'] == ('tirzepatide' if suffix=='TIRZ' else 'semaglutide')
                assert row['population'] == ('weight_management' if j>=2 else 'original_spontaneous_ps')
                assert row['restriction'] == ('US occurrence, both arms' if block==0 else suffix.lower()+'_evidence')
                check_against_main(root, row, 'reference_')
                p.draw(row, panel, sc, top+23+78*j, COLORS[i], 'circle', x+400, 'restricted', 6.8)
                p.draw(row, panel, sc, top+55+78*j, MID, 'open diamond', x+400, 'reference', 7.4)
        p.text(x+108.5, 861, 'ROR (log scale)', 21, False, MID, 'middle')
        p.s.append('</g>')
    p.line(14, 878, 1256, 878)
    p.symbol(25,908,'circle',INK,7)
    p.text(44,915,'After restriction')
    p.symbol(255,908,'open diamond',MID,7.4)
    p.text(274,915,'Before restriction')
    p.text(1254,915,'Orforglipron vs the indicated comparator',21,False,MID,'end')
    p.save()


def s6(root):
    p = Plot(root, 6, 988, 'Cumulative reporting odds by month of first FDA receipt',
             'Cumulative estimates from April 2026 through each indicated cutoff. Open circles show sparse '
             'estimates. Successive samples share reports.', ('comparator','event','cutoff_date'), 24)
    dates = ('2026-04-30','2026-05-31','2026-06-30','2026-07-31','2026-08-31','2026-09-30')
    for i, panel in enumerate('abcd'):
        row, col = divmod(i, 2)
        drug, event, color = COMPARATORS[col], EVENTS[row], COLORS[row]
        p.s.append(f'<g id="panel_{panel}">')
        left, top = (16,655)[col], (72,493)[row]
        p.heading(left, top-32, panel, f'{event.title()}, orforglipron vs {drug}')
        p.line(left, top-16, left+599, top-16, INK, 2)
        sc = Scale(.33,6,top+314,top)
        for tick in (.5,1,2,4):
            y = sc(tick)
            p.text(left+39, y+7, tick, 21, False, MID, 'end')
            p.line(left+52, y, left+599, y, MID if tick==1 else GRID, 1.9 if tick==1 else 1.2, tick==1)
        p.line(left+52, sc.start, left+599, sc.start, MID)
        xx = [left+88+95*j for j in range(6)]
        data = [p.lookup[drug,event,date] for date in dates]
        for prev, cur in zip(data, data[1:]):
            assert all(u < v for u, v in zip(counts(prev),counts(cur)))
        check_against_main(root, data[-1])
        yy = [sc(float(r['ror_mh'])) for r in data]
        for j in range(5):
            p.line(xx[j],yy[j],xx[j+1],yy[j+1],color,2.5)
        for x, r, month in zip(xx, data, ('Apr','May','Jun','Jul','Aug','Sep')):
            day = r['cutoff_date'][-2:]
            p.line(x, sc.start, x, sc.start+6, MID)
            p.text(x, sc.start+31, f'{day} {month}', 21, False, MID, 'middle')
            marker = 'open circle' if r['sparse']=='1' else 'circle'
            p.draw(r, panel, sc, x, color, marker, radius=6.8)
        p.s.append('</g>')
    p.text(635, 884, 'Cumulative cutoff for first FDA receipt in 2026', 22, True, INK, 'middle')
    p.line(14,905,1256,905)
    p.symbol(25,935,'open circle',INK,6.8)
    p.text(44,942,'Fewer than five event reports in either group')
    p.text(1254,942,'Reporting odds ratio (log scale) with 95% CI',21,False,MID,'end')
    p.text(16,972,'Successive cutoffs include overlapping samples.',21,False,MID)
    p.save()


def s7(root):
    p = Plot(root, 7, 1248, 'Reporting odds by first receipt month, time window and model',
             'The first six rows of each comparison use non-overlapping months. Four shaded rows show '
             'overlapping windows with quarter strata. The last row adds month strata to reporter category.',
             ('panel','row','receipt','model','event'), 44)
    p.text(16, 44, 'Receipt', 22, True)
    p.text(172, 44, 'Strata', 21, True, INK, 'middle')
    p.text(314, 30, 'Selected reports', 21, True, INK, 'middle')
    p.text(314, 57, 'OFG vs comparator', 21, False, MID, 'middle')
    for i,x in enumerate((420,846)):
        p.text(x+116, 44, EVENTS[i].title(), 23, True, INK, 'middle')
        p.text(x+408, 44, 'ROR (95% CI)', 21, True, INK, 'end')
    p.line(14, 74, 1256, 74, INK, 2)
    receipt = ('April','May','June','July','August','September',
               'Apr–Sep','May–Sep','Jun–Sep','Jul–Sep','Apr–Sep')
    windows = ('M4','M5','M6','M7','M8','M9','full','May_Sep','Jun_Sep','Q3','full')
    models = ['R']*6 + ['RQ']*4 + ['RM']
    for panel, drug, top in zip('ab',COMPARATORS,(129,633)):
        p.s.append(f'<g id="panel_{panel}">')
        p.heading(16,top-16,panel,f'Orforglipron vs {drug}')
        p.shade(top+240,160)
        for offset in (0,240,400,440):
            p.line(14, top+offset, 1256, top+offset)
        axes = [Scale(.33,5.9,x,x+232) for x in (420,846)]
        for sc in axes:
            p.axis(sc,top,top+440,[.5,1,2,4],panel=='b')
            if panel=='b':
                p.text(sc.start+116, top+497, 'ROR (log scale)', 21, False, MID, 'middle')
        selected = []
        for j, (period, model, window) in enumerate(zip(receipt,models,windows)):
            cy = top+20+40*j
            p.text(16, cy+7, period)
            p.text(172, cy+7, model, 21, False, MID, 'middle')
            pair = []
            for i, sc in enumerate(axes):
                r = p.lookup[panel,str(j+1),period,model,EVENTS[i]]
                assert r['window']==window and r['comparator'].lower()==drug
                pair.append(counts(r))
                if j == 6:
                    check_against_main(root, r)
                marker = ('open ' if r['sparse']=='1' else '') + ('circle','square')[i]
                p.draw(r, panel, sc, cy, COLORS[i], marker, sc.start+408,
                       radius=6.4 if r['sparse']=='1' else 5.5)
            assert pair[0] == pair[1]
            selected.append(pair[0])
            p.text(314,cy+7,f'{pair[0][0]:,} vs {pair[0][1]:,}',21,False,INK,'middle')
        assert selected[6] == selected[10]
        for skip in range(4):
            assert selected[6+skip] == tuple(map(sum, zip(*selected[skip:6])))
        p.s.append('</g>')
    p.line(14,1147,1256,1147)
    p.text(16,1182,'R, reporter. RQ, reporter and quarter. RM, reporter and month.',21,False,MID)
    p.text(1254,1182,'OFG, orforglipron.',21,False,MID,'end')
    p.symbol(24,1212,'open square',PURPLE,6.4)
    p.text(43,1219,'Fewer than five event reports in either group')
    p.text(1254,1219,'Shaded time windows overlap.',21,False,MID,'end')
    p.save()


def build(root):
    root = Path(root)
    for subdir in ('figures', 'qa'):
        (root/subdir).mkdir(parents=True, exist_ok=True)
    for fn in (s2,s5,s6,s7):
        fn(root)


if __name__ == '__main__':
    build(Path(__file__).resolve().parents[1])
