"""Step L of DR4-OPEN-READ.md: the sky's numbers per separation bin beside the law's.

Reads data/dr4_wx_sky.txt (step R on the sky) and data/dr4_wx_law.txt (the law's predicted
velocity scale from the tables of WB5) and prints, per wide separation bin:
  - the sky's two numbers (reference without companions = "ceiling"; companion-matched) with
    their 5th and 95th percentiles of the resamples;
  - the upper 95 per cent end of the ceiling, for the main sample and for the variant where it
    is highest (the plan's "bound"), each also widened by the measured ratio of the interval
    with the eccentricity law refitted in every resample to the interval with it held fixed;
  - the law's gamma at strengths 0.8 and 1 (Newton's node, clean strata pooled, from the median);
  - the largest strength each bin allows: the strength at which a straight interpolation through
    (0, 1), (0.8, gamma_law(0.8)), (1, gamma_law(1)) reaches the upper end. 0 if the upper end
    lies below 1; "not bounded below 1" if it lies above gamma_law(1). The response of the law
    is not linear in strength, so this is an interpolation and is named as one.

    py -X utf8 calcs/dr4_wx_lawread.py      -> data/dr4_wx_lawread.txt
"""
import datetime
import hashlib
import io
import os
import re
import sys

SKY, LAW, OUT = 'data/dr4_wx_sky.txt', 'data/dr4_wx_law.txt', 'data/dr4_wx_lawread.txt'
BINS = ('2-6 kAU', '6-20 kAU', '20-50 kAU')
CELL = re.compile(r'([0-9.]+) \(([0-9.]+)-([0-9.]+)\) \[([0-9.]+), ([0-9.]+)\]')


def block(lines, header):
    """variant rows of the block starting at the line that begins with `header`"""
    i = next(k for k, l in enumerate(lines) if l.strip().startswith(header))
    rows = {}
    for l in lines[i + 1:]:
        if 'syst. min-max' in l:
            break
        name, rest = l.split(':', 1)
        cells = CELL.findall(rest)
        if len(cells) == 3:
            rows[name.strip()] = [tuple(float(x) for x in c) for c in cells]
    return rows


def strength(u, g08, g1):
    if u <= 1.0:
        return 0.0, '0 (upper end below 1)'
    if u <= g08:
        s = 0.8 * (u - 1.0) / (g08 - 1.0)
        return s, '%.2f' % s
    if u <= g1:
        s = 0.8 + 0.2 * (u - g08) / (g1 - g08)
        return s, '%.2f' % s
    return None, 'not bounded below 1'


def main():
    if os.path.exists(OUT) and '--force' not in sys.argv:
        raise SystemExit('record exists, not overwritten: ' + OUT)
    sky = io.open(SKY, encoding='utf-8').read().split('\n')
    law = io.open(LAW, encoding='utf-8').read().split('\n')
    out = []

    def say(s=''):
        print(s)
        out.append(s)

    say('dr4_wx_lawread.py: step L, the sky per separation bin beside the law')
    say('UTC (clock): ' + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
    for p in ('calcs/dr4_wx_lawread.py', SKY, LAW):
        say('sha256 ' + p + ' ' + hashlib.sha256(io.open(p, 'rb').read()).hexdigest())
    ceil = block(sky, 'gamma_ceiling [s] bins')
    mat = block(sky, 'gamma_matched [s] bins')
    # the law: first line "node Newton pooled amp 0.8: b1 .. b2 .. b3 .. | amp 1: b1 .. b2 .. b3 .."
    ll = next(l for l in law if l.strip().startswith('node Newton pooled amp 0.8'))
    nums = [float(x) for x in re.findall(r'b[123] ([0-9.]+)', ll)]
    g08, g1 = nums[:3], nums[3:]
    # widening ratios of the bootstrap check
    bl = next(l for l in sky if l.strip().startswith('ceiling [s]:') and 'kAU' in l and '(' in l and 'thr' not in l)
    ratio = [float(x) for x in re.findall(r'kAU ([0-9.]+) \(', bl)]
    say('law (Newton node, pooled, median): strength 0.8: %s; strength 1: %s' % (g08, g1))
    say('widening ratios (alpha refitted / alpha fixed), ceiling, separation bins: %s' % ratio)
    say('variants read: %d (ceiling), %d (matched)' % (len(ceil), len(mat)))
    say()
    for j, b in enumerate(BINS):
        c, m = ceil['main'][j], mat['main'][j]
        hi_name = max(ceil, key=lambda k: ceil[k][j][4])
        ch = ceil[hi_name][j]
        lo_name = min(mat, key=lambda k: mat[k][j][3])
        ml = mat[lo_name][j]
        say('%s' % b)
        say('  sky, reference without companions: %.4f [%.4f, %.4f]; companion-matched: %.4f [%.4f, %.4f]'
            % (c[0], c[3], c[4], m[0], m[3], m[4]))
        say('  law: %.4f at strength 0.8, %.4f at strength 1' % (g08[j], g1[j]))
        say('  matched estimate, lowest variant (%s): %.4f, lower 95 per cent end %.4f -> lead condition (above 1): %s'
            % (lo_name, ml[0], ml[3], 'yes' if ml[3] > 1 else 'no'))
        for label, pt, up in (('main sample', c[0], c[4]), ('highest variant (%s)' % hi_name, ch[0], ch[4])):
            upw = pt + (up - pt) * ratio[j]
            say('  upper 95 per cent end of the ceiling, %s: %.4f; widened by %.2f: %.4f' % (label, up, ratio[j], upw))
            for nm, u in (('as printed', up), ('widened', upw)):
                s, txt = strength(u, g08[j], g1[j])
                say('    largest strength allowed (%s, by interpolation): %s; law at 0.8 %s, law at 1 %s the upper end'
                    % (nm, txt, 'above' if g08[j] > u else 'not above', 'above' if g1[j] > u else 'not above'))
        say()
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(out) + '\n')
    print('written ' + OUT)


if __name__ == '__main__':
    main()
