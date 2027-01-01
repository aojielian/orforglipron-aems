"""Build Figs. S1 and S3 from the frozen aggregate tables. Python 3.9+."""
import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path
from xml.sax.saxutils import escape


INK, MID, GRID = '#162F44', '#466073', '#D6E1E6'
BLUE, ZERO, RUST = '#215887', '#F8F9F6', '#A33C13'
GROUPS = {'orforglipron': 3040, 'semaglutide': 22997, 'tirzepatide': 36591}
BG = 514309
WIDTH, LEFT, STEP = 1270, 294, 320
NS = '{http://www.w3.org/2000/svg}'


def read(root, name):
    with (root / 'data' / f'Fig{name}_data.tsv').open(encoding='utf-8', newline='') as fp:
        return list(csv.DictReader(fp, delimiter='\t'))


def key(row):
    return row['pt'].capitalize(), row['drug']


def validate(root):
    """Check the 51 entries, 18 shared Fig. 2b rows and 18 Bayesian cells."""
    profiles = {key(r): r for r in read(root, '2') if r['panel'] == 'profile'}
    s1, s3 = read(root, 'S1'), read(root, 'S3')
    a = {key(r): (i, r) for i, r in enumerate(s1, 2)}
    b = {key(r): (i, r) for i, r in enumerate(s3, 2)}
    order = {int(r['sort_order']): r['pt'] for r in s1}
    assert set(order) == set(range(1, 18)) and len(set(order.values())) == 17
    terms = [order[i] for i in range(1, 18)]
    assert len(a) == len(s1) == 51 and len(b) == len(s3) == 18
    assert set(a) == {(t, d) for t in terms for d in GROUPS}
    assert set(b) == set(profiles) == {(t, d) for t in terms[:6] for d in GROUPS}
    for (t, d), (_, r) in a.items():
        assert int(r['sort_order']) == terms.index(t) + 1
        assert (r['term_context'] == 'selected_six') == (t in terms[:6])
        cells = [int(r[w]) for w in 'abcd']
        x, y, z, w = cells
        assert min(cells) > 0 and r['no_variation'] == r['zero_correction'] == '0'
        assert x + y == int(r['n_drug']) == GROUPS[d]
        assert z + w == int(r['n_background']) == BG
        assert all(int(a[t, drug][1]['c']) == z for drug in GROUPS)
        ratio = x * w / (y * z)
        h = math.exp(1.959963984540054 * math.sqrt(sum(1 / n for n in cells)))
        for field, value in zip(('ror', 'ci_low', 'ci_high', 'log2_ror'),
                                (ratio, ratio / h, ratio * h, math.log2(ratio))):
            assert math.isclose(float(r[field]), value, rel_tol=1e-12)
        if (t, d) in b:
            other = profiles[t, d]
            for field in ('a', 'b', 'c', 'd', 'n_drug', 'n_background',
                          'ror', 'ci_low', 'ci_high', 'log2_ror'):
                assert math.isclose(float(r[field]), float(other[field]), rel_tol=1e-12)
            bayes = b[t, d][1]
            assert bayes['metric'] == 'EBGM05' and float(bayes['value']) > 0
            assert bayes['model'] == 'two_gamma_poisson_marginal_mle'
            assert int(bayes['group_n']) == GROUPS[d] and int(bayes['observed']) == x
            event_total = z + sum(int(a[t, drug][1]['a']) for drug in GROUPS)
            expected = GROUPS[d] * event_total / (BG + sum(GROUPS.values()))
            assert math.isclose(expected, float(bayes['expected_e']), rel_tol=1e-12)
    assert float(b['Diarrhoea', 'orforglipron'][1]['value']) == 1.9983992 < 2
    assert {k for k, (_, r) in b.items() if int(r['observed']) < 3} == {
        ('Acute kidney injury', 'orforglipron')}
    return terms, a, b


def rgb(hexcode):
    return [int(hexcode[i:i+2], 16) for i in (1, 3, 5)]


def colors(z, limit):
    # Use the full log2 value for sRGB interpolation. Never silently clip a cell.
    assert math.isfinite(z) and abs(z) <= limit
    base, end = rgb(ZERO), rgb(BLUE if z < 0 else RUST)
    vals = [round(s + (f - s) * abs(z) / limit) for s, f in zip(base, end)]

    def luminance(channels):
        def linear(c):
            return c / 12.92 if c <= .04045 else ((c + .055) / 1.055) ** 2.4
        return sum(w * linear(v / 255) for w, v in zip((.2126, .7152, .0722), channels))
    lum = luminance(vals)
    dark = '#081824'
    ratio_dark, ratio_light = (lum + .05) / (luminance(rgb(dark)) + .05), 1.05 / (lum + .05)
    assert max(ratio_dark, ratio_light) >= 4.5
    return '#%02X%02X%02X' % tuple(vals), dark if ratio_dark >= ratio_light else '#FFFFFF'


def plot(root, fig, terms, data):
    bayes = fig == 'S3'
    metric, limit = ('EBGM05', 6) if bayes else ('ROR', 10)
    top, step = 119, 62 if bayes else 47
    bottom = top + step * len(terms) + (0 if bayes else 7)
    height = bottom + 134
    title = ('Bayesian reporting profiles of six targeted preferred terms' if bayes
             else 'Reporting profiles of targeted and frequent preferred terms')
    desc = ('Each cell shows the observed report count and the posterior fifth percentile.'
            if bayes else 'Each cell shows the event-report count and reporting odds ratio.')
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="174mm" '
           f'height="{174 * height / WIDTH:.4f}mm" viewBox="0 0 {WIDTH} {height}">',
           f'<title>{title}</title><desc>{desc} Shading shows log base 2 of {metric}.</desc>',
           f'<defs><linearGradient id="{fig}_scale" color-interpolation="sRGB">'
           f'<stop offset="0" stop-color="{BLUE}"/><stop offset="0.5" stop-color="{ZERO}"/>'
           f'<stop offset="1" stop-color="{RUST}"/></linearGradient></defs>',
           f'<rect width="{WIDTH}" height="{height}" fill="#FFFFFF"/>']
    add = svg.append

    def label(x, y, value, size=22, bold=False, color=INK, anchor='start'):
        add(f'<text x="{x}" y="{y}" font-family="Arial, Liberation Sans, sans-serif" '
            f'font-size="{size}" font-weight="{700 if bold else 400}" fill="{color}" '
            f'text-anchor="{anchor}" style="font-variant-numeric:tabular-nums">'
            f'{escape(str(value))}</text>')

    def rule(x, y, end, color=GRID, width=1.4):
        add(f'<line x1="{x}" y1="{y}" x2="{end}" y2="{y}" stroke="{color}" '
            f'stroke-width="{width}"/>')

    add(f'<g id="{fig}_headers">')
    label(16, 101, 'MedDRA preferred term', 22, True)
    for j, (drug, size) in enumerate(GROUPS.items()):
        x = LEFT + STEP * j
        label(x + 160, 34, drug.capitalize(), 24, True, INK, 'middle')
        label(x + 160, 64, f'N = {size:,}', 21, False, MID, 'middle')
        rule(x + 3, 78, x + STEP - 3)
        label(x + 106, 104, 'n', 21, True, INK, 'end')
        label(x + 265, 104, metric, 21, True, INK, 'end')
    rule(16, 116, 1254, INK, 2.2)
    add('</g>')
    log = []
    for i, term in enumerate(terms):
        y = top + step * i + (7 if i >= 6 else 0)
        cy = y + step // 2 + 8
        add(f'<g id="{fig}_row{i+1:02}">')
        if i == 6:
            rule(16, y - 3.5, 1254, MID, 1.6)
        elif i:
            rule(16, y, LEFT - 12)
        label(16, cy, term.replace('Diarrhoea', 'Diarrhea'))
        for j, drug in enumerate(GROUPS):
            row_num, r = data[term, drug]
            x = LEFT + j * STEP
            value = float(r['value' if bayes else 'ror'])
            z = math.log2(value) if bayes else float(r['log2_ror'])
            n = int(r['observed' if bayes else 'a'])
            sparse = bayes and n < 3
            count = f'{n:,}' + ('*' if sparse else '')
            estimate = f'{value:.3f}' if bayes else f'{value:.2f}'
            bg, fg = colors(z, limit)
            cell = f'{fig}_r{i+1:02}_c{j+1}'
            add(f'<g id="{cell}">')
            add(f'<rect x="{x+2}" y="{y+1.5}" width="{STEP-4}" height="{step-3}" fill="{bg}"/>')
            label(x + 106, cy, count, 22, not bayes, fg, 'end')
            label(x + 265, cy, estimate, 22, bayes, fg, 'end')
            add('</g>')
            log.append(dict(source_table=f'Fig{fig}_data.tsv', source_row=row_num, svg_id=cell,
                            term_display=term.replace('Diarrhoea', 'Diarrhea'),
                            n_display=count, estimate_display=estimate,
                            log2_for_color=repr(z), color_limit_abs=limit, clipped=0,
                            fill=bg, foreground=fg, sparse_mark=int(sparse),
                            EBGM05_ge_2=int(value >= 2) if bayes else '',
                            display_minus_source=repr(float(estimate) - value),
                            **r))
        add('</g>')
    rule(16, bottom + 3, 1254, INK, 2)
    add(f'<g id="{fig}_key">')
    label(16, bottom + 44, f'Color by log₂ {metric}', 22, True)
    start, length = LEFT + 22, 914
    add(f'<rect x="{start}" y="{bottom+25}" width="{length}" height="19" '
        f'fill="url(#{fig}_scale)"/>')
    for i, k in enumerate((-limit, -limit//2, 0, limit//2, limit)):
        x = start + i * length / 4
        add(f'<line x1="{x}" x2="{x}" y1="{bottom+44}" y2="{bottom+50}" '
            f'stroke="{MID}" stroke-width="1.5"/>')
        label(x, bottom + 74, str(k).replace('-', '−'), 21, False, MID, 'middle')
    note = ('n, observed reports with the term. An asterisk (*) marks fewer than three reports.'
            if bayes else f'n, reports with the term. Each drug group is compared with {BG:,} reports mentioning none of the three drugs.')
    label(16, bottom + 111, note, 21, False, MID)
    add('</g></svg>')
    out = root / 'figures' / f'Fig_{fig}.svg'
    out.write_text('\n'.join(svg) + '\n', encoding='utf-8')
    # Check serialized text, count and fill against the keyed source mapping.
    doc = ET.parse(out)
    for rec in log:
        g = doc.find(f'.//{NS}g[@id="{rec["svg_id"]}"]')
        assert g is not None
        assert g.find(NS + 'rect').get('fill') == rec['fill']
        assert [node.text for node in g.findall(NS + 'text')] == [
            rec['n_display'], rec['estimate_display']]
    with (root / 'qa' / f'Fig_{fig}_values.tsv').open('w', encoding='utf-8', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=list(log[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(log)


def build(root):
    root = Path(root)
    terms, s1, s3 = validate(root)
    for path in ('figures', 'qa'):
        (root / path).mkdir(exist_ok=True, parents=True)
    plot(root, 'S1', terms, s1)
    plot(root, 'S3', terms[:6], s3)


if __name__ == '__main__':
    build(Path(__file__).resolve().parents[1])
