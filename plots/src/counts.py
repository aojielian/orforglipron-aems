"""Draw S4 and S8 from the frozen report-level summaries (Python 3.9+, stdlib)."""
import csv
from math import isclose
from pathlib import Path
from xml.sax.saxutils import escape
import xml.etree.ElementTree as ET

INK, MID, GRID, TEAL = '#162F44', '#466073', '#D6E1E6', '#006C70'
FONT = 'Arial, Liberation Sans, sans-serif'
W = 1270


def read(root, sheet):
    with (root / 'data' / (sheet + '.tsv')).open(encoding='utf-8-sig', newline='') as fp:
        return [dict(r, source_table=sheet + '.tsv', source_row=i)
                for i, r in enumerate(csv.DictReader(fp, delimiter='\t'), 2)]


class Figure:
    def __init__(self, name, h, title, desc):
        self.name = name
        self.rows = []
        self.items = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="174mm" height="{174*h/W:.4f}mm" viewBox="0 0 {W} {h}">',
            f'<title>{escape(title)}</title>', f'<desc>{escape(desc)}</desc>',
            '<rect width="100%" height="100%" fill="white"/>']

    def text(self, x, y, s, size=21, bold=False, anchor='start', c=INK):
        self.items.append(f'<text x="{x}" y="{y}" font-family="{FONT}" font-size="{size}" '
                          f'font-weight="{700 if bold else 400}" text-anchor="{anchor}" '
                          f'fill="{c}" style="font-variant-numeric:tabular-nums">{escape(str(s))}</text>')

    def rect(self, x, y, w, h, color):
        assert w >= 0 and h >= 0
        self.items.append(f'<rect x="{x:.6f}" y="{y}" width="{w:.6f}" height="{h}" fill="{color}"/>')

    def rule(self, x, y, x2, y2, c=GRID, width=1.4):
        self.items.append(f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{width}"/>')

    def panel(self, letter, y, heading):
        self.start(self.name + '_' + letter)
        self.text(16, y, letter, 27, True, c=TEAL)
        self.text(50, y, heading, 23, True)
        self.rule(16, y+17, 1254, y+17, INK, 2)

    def start(self, gid):
        self.items.append(f'<g id="{gid}">')

    def end(self):
        self.items.append('</g>')

    def log(self, row, gid, key, display, **kwargs):
        self.rows.append(dict(source_table=row['source_table'], source_row=row['source_row'],
                              source_key=key, svg_id=gid, display=display, **kwargs))

    def save(self, root):
        svg = '\n'.join(self.items + ['</svg>', ''])
        xml = ET.fromstring(svg)
        tags = [g.get('id') for g in xml.findall('.//{*}g')]
        assert len(tags) == len(set(tags))
        assert len({r['source_key'] for r in self.rows}) == len(self.rows)
        assert {r['svg_id'] for r in self.rows} <= set(tags)
        (root / 'figures' / (self.name+'.svg')).write_text(svg, encoding='utf-8')
        with (root / 'qa' / (self.name+'_values.tsv')).open('w', encoding='utf-8', newline='') as fp:
            writer = csv.DictWriter(fp, fieldnames=list(self.rows[0]), delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(self.rows)


def s4(root):
    data = read(root, 'FigS4_data')
    by_code = {r['outcome_code']: r for r in data}
    order = [('HO', 'Hospitalization'), ('DE', 'Death'), ('LT', 'Life-threatening'),
             ('DS', 'Disability'), ('CA', 'Congenital anomaly'), ('RI', 'Required intervention'),
             ('OT', 'Other serious outcome')]
    summary = [('ANY_SERIOUS', 'Any serious code'), ('NO_OUTCOME_CODE', 'No serious code')]
    assert len(data) == len(by_code) == 9
    assert {r['group'] for r in data} == {'all_target'}
    assert {int(r['denominator']) for r in data} == {3047}
    N = int(data[0]['denominator'])
    assert [int(by_code[k]['n']) for k, _ in summary] == [138, 2909]
    assert sum(int(by_code[k]['n']) for k, _ in summary) == N
    assert int(by_code['CA']['n']) == 0
    f = Figure('Fig_S4', 789, 'Serious outcome codes in orforglipron reports',
               'The seven codes can overlap. The second panel counts each report once, '
               'according to whether it contains at least one serious outcome code.')
    x, width = 320, 665
    for letter, top, heading, note, entries, ticks in [
            ('a', 39, 'Individual serious outcome codes', 'A report may have more than one code.',
             order, [0, 0.5, 1, 1.5, 2, 2.5]),
            ('b', 531, 'Reports with and without serious codes', 'Each report is counted once.',
             summary, [0, 25, 50, 75, 100])]:
        f.panel(letter, top, heading)
        f.text(1254, top, note, 21, False, 'end', MID)
        f.text(16, top+54, 'Outcome code' if letter == 'a' else 'Report category', 21, True)
        f.text(x+width/2, top+54, 'Reports (%)', 21, True, 'middle')
        f.text(1150, top+54, 'Reports, n/N', 21, True, 'end')
        f.text(1254, top+54, '%', 21, True, 'end')
        y0 = top+71
        bottom = y0+len(entries)*47
        for t in ticks:
            xx = x+width*t/ticks[-1]
            f.rule(xx, y0, xx, bottom, GRID if t else MID)
            f.text(xx, bottom+28, t, 21, False, 'middle', MID)
        f.rule(x, bottom, x+width, bottom, MID, 1.6)
        for i, (code, label) in enumerate(entries):
            r = by_code[code]
            n = int(r['n'])
            pct = 100*n/N
            assert isclose(pct, float(r['percent']), rel_tol=0, abs_tol=5.01e-7)
            assert 0 <= pct <= ticks[-1]
            center = y0 + 23.5 + i*47
            count, share = f'{n:,}/{N:,}', f'{pct:.2f}'
            gid = 'S4_' + code
            f.start(gid)
            f.text(16, center+7, label + (f' ({code})' if letter == 'a' else ''))
            f.rect(x, center-11, width*pct/ticks[-1], 22, '#81ACBB' if code == 'NO_OUTCOME_CODE' else TEAL)
            f.text(1150, center+7, count, anchor='end')
            f.text(1254, center+7, share, anchor='end')
            f.end()
            f.log(r, gid, r['group']+'|'+code, count+' ('+share+'%)', panel=letter, label=label,
                  n=n, N=N, source_percent=r['percent'], percent_from_counts=pct,
                  axis_max_percent=ticks[-1], check='PASS (n/N within source percent precision)')
        f.end()
    f.rule(16, 742, 1254, 742)
    f.text(16, 774, f'All {N:,} spontaneous reports listing orforglipron as a primary suspect. Percent scales differ between panels.', c=MID)
    f.save(root)


CATEGORIES = ('consumer', 'known_hcp', 'lawyer', 'other_unknown')
PAIRS = [('ALL_SEMA', 'semaglutide'), ('ALL_TIRZ', 'tirzepatide')]
CROSS = [('Q2', '2026Q2'), ('Q2', '2026Q3'), ('Q3', '2026Q3')]


def classify(r, prefix=''):
    return [int(r[prefix+k]) for k in CATEGORIES]


def check_s8(rows, raw):
    index = {}
    for r in rows:
        key = tuple(r[k] for k in ('panel', 'cohort', 'arm', 'first_receipt_quarter', 'archive_quarter'))
        assert key not in index and r['analysis_set'] == 'ALL'
        assert (r['cohort'], r['comparison']) in PAIRS
        assert r['drug'] == ('orforglipron' if r['arm'] == 'target' else r['comparison'])
        index[key] = r
        N, blanks = int(r['N']), int(r['occp_blank'])
        assert 0 <= blanks <= N and isclose(100*blanks/N, float(r['occp_blank_pct']), abs_tol=1e-10, rel_tol=0)
        before, after = classify(r), classify(r, 'filled_')
        assert sum(before) == sum(after) == N and min(before + after) >= 0
        assert before == [int(r['occp_CN']), sum(int(r['occp_'+k]) for k in ('MD', 'PH', 'HP')),
                          int(r['occp_LW']), blanks + int(r['occp_OT']) + int(r['occp_other'])]
        fills = [int(r[k]) for k in ('fill_qual_5', 'fill_qual_1_2_3', 'fill_qual_4')]
        assert sum(fills) + int(r['unresolved_qualification']) + int(r['unresolved_metadata_conflict']) == blanks
        assert after == [a+b for a, b in zip(before, fills+[-sum(fills)])]
    assert len(index) == 20
    for cohort, _ in PAIRS:
        for arm in ('target', 'comparator'):
            for receipt in ('Q2', 'Q3'):
                a = index['a', cohort, arm, receipt, 'All']
                parts = [index['b', cohort, arm, q, archive] for q, archive in CROSS if q == receipt]
                for var in ('N', 'occp_blank') + CATEGORIES + tuple('filled_'+k for k in CATEGORIES):
                    assert int(a[var]) == sum(int(b[var]) for b in parts)
    assert len(raw) == 2 and {r['archive_quarter'] for r in raw} == {'2026Q2', '2026Q3'}
    for r in raw:
        assert r['scope'] == 'raw_DEMO_rows' and r['occp_code'] == 'missing'
        assert isclose(100*int(r['n'])/int(r['N']), float(r['pct']), abs_tol=1e-10, rel_tol=0)
    return index


def s8(root):
    data = read(root, 'FigS8_data')
    raw = read(root, 'FigS8_archive')
    index = check_s8(data, raw)
    f = Figure('Fig_S8', 1290, 'Reporter categories and missing occupation codes',
               'Within each comparison, paired bars show original and XML-supplemented reporter categories. '
               'The table separates first receipt from the archive containing the retained version.')
    def log(key, r, display):
        gid = 'S8_' + '_'.join(key)
        archive = key[0] == 'raw'
        counts = {} if archive else {pre+k: r[pre+k] for pre in ('', 'filled_') for k in CATEGORIES}
        f.log(r, gid, '|'.join(key), display, panel='b' if archive else key[0],
              drug='' if archive else r['drug'], first_receipt_quarter=r.get('first_receipt_quarter', ''),
              archive_quarter=r['archive_quarter'], blank=r['n' if archive else 'occp_blank'], N=r['N'],
              blank_percent=r['pct' if archive else 'occp_blank_pct'],
              **{pre+k: counts.get(pre+k, '') for pre in ('', 'filled_') for k in CATEGORIES},
              check='PASS (raw DEMO n/N)' if archive else 'PASS (classification, XML fills, blanks and archive totals)')
        f.start(gid)

    f.panel('a', 39, 'Reporter categories by quarter of first FDA receipt')
    f.text(16, 91, 'Each bar represents 100% of reports in that row. Counts below the bars follow the category order.', c=MID)
    lefts, width = (240, 670), 402
    colors = ['#254860', '#81ACBB', '#A04B18', '#E1E9ED']
    offsets = (0, 139, 220, 323)
    centers = (61, 171, 266, 361)
    for x, title in zip(lefts, ('Original classification', 'With XML supplementation')):
        f.text(x+width/2, 136, title, 22, True, 'middle')
        f.rule(x, 149, x+width, 149)
        for dx, label, color in zip(offsets, ('Consumer', 'HCP', 'Lawyer', 'Other'), colors):
            f.rect(x+dx, 166, 16, 16, color)
            f.text(x+dx+22, 182, label)
    f.text(16, 182, 'Drug', 21, True)
    f.text(182, 182, 'Receipt', 21, True, 'middle')
    f.text(1254, 136, 'Original blanks', 21, True, 'end')
    f.text(1254, 182, 'n/N', 21, False, 'end')
    f.rule(16, 199, 1254, 199)
    for pair, (cohort, name) in enumerate(PAIRS):
        top = 234 + 310*pair
        f.text(16, top, name.capitalize()+' comparison', 22, True)
        for i, arm in enumerate(('target', 'comparator')):
            y = top + 20 + i*128
            if i:
                f.rule(16, y-9, 1254, y-9)
            f.text(16, y+58, 'Orforglipron' if i == 0 else name.capitalize())
            for j, receipt in enumerate(('Q2', 'Q3')):
                yy = y + j*60
                key = ('a', cohort, arm, receipt, 'All')
                r = index[key]
                N = int(r['N'])
                blanks = f"{int(r['occp_blank']):,}/{N:,}"
                two = [classify(r), classify(r, 'filled_')]
                labels = [' | '.join(f'{n:,}' for n in group) for group in two]
                log(key, r, 'Original '+labels[0]+' / With XML '+labels[1]+' / Blanks '+blanks)
                f.text(182, yy+29, receipt, anchor='middle')
                for x, counts in zip(lefts, two):
                    cum = 0
                    for dx, n, color in zip(centers, counts, colors):
                        # Zero-width segments remain zero. The count line resolves very small segments.
                        f.rect(x+width*cum/N, yy, width*n/N, 18, color)
                        f.text(x+dx, yy+44, f'{n:,}', anchor='middle')
                        cum += n
                    assert cum == N
                f.text(1254, yy+29, blanks, anchor='end')
                f.end()
        f.rule(16, top+273, 1254, top+273)
    f.end()
    f.panel('b', 862, 'Blank occupation codes by first receipt and retained archive')
    f.text(1254, 862, 'Original blanks, n/N (%)', 21, False, 'end', MID)
    centers_b = (438, 763, 1088)
    f.rect(601, 881, 324, 266, '#EFF4F6')
    f.text(16, 912, 'First receipt', 21, True)
    f.text(16, 941, 'Retained archive', 21, False, c=MID)
    for x, (receipt, archive) in zip(centers_b, CROSS):
        f.text(x, 912, receipt, 21, True, 'middle')
        f.text(x, 941, archive[-2:], 21, False, 'middle', MID)
    f.rule(16, 955, 1254, 955)
    for pair, (cohort, name) in enumerate(PAIRS):
        top = 986+97*pair
        f.text(16, top, name.capitalize()+' comparison', 21, True)
        for i, arm in enumerate(('target', 'comparator')):
            y = top+28+30*i
            f.text(16, y, 'Orforglipron' if i == 0 else name.capitalize())
            for x, (receipt, archive) in zip(centers_b, CROSS):
                key = ('b', cohort, arm, receipt, archive)
                r = index[key]
                value = f"{int(r['occp_blank']):,}/{int(r['N']):,} ({float(r['occp_blank_pct']):.1f}%)"
                log(key, r, value)
                f.text(x, y, value, anchor='middle')
                f.end()
    f.rule(16, 1155, 1254, 1155)
    f.text(16, 1188, 'All raw DEMO rows before version selection and cohort restrictions', 21, True)
    for x, r in zip((16, 670), sorted(raw, key=lambda r: r['archive_quarter'])):
        value = f"{r['archive_quarter'][-2:]} archive     {int(r['n']):,}/{int(r['N']):,} blank ({float(r['pct']):.1f}%)"
        log(('raw', r['archive_quarter']), r, value)
        f.text(x, 1221, value)
        f.end()
    f.rule(16, 1239, 1254, 1239)
    f.text(16, 1273, 'Q2, April–June 2026. Q3, July–September 2026. The two comparisons share reports.', c=MID)
    f.end()
    assert len(f.rows) == 22
    f.save(root)


def build(root):
    root = Path(root)
    for sub in ('figures', 'qa'):
        (root / sub).mkdir(parents=True, exist_ok=True)
    s4(root)
    s8(root)


if __name__ == '__main__':
    build(Path(__file__).resolve().parents[1])
