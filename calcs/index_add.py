"""index_add.py: add one row to IDEA-INDEX.md, in the group the idea is about

A row is added in the same commit as every new verdict (see the head of IDEA-INDEX.md).

usage, from the repository root:
    py -X utf8 calcs/index_add.py GROUP "idea" "property" "data" "verdict" "date" "where"
example:
    py -X utf8 calcs/index_add.py GAS "Do gas-rich dwarfs sit at the equation with gas counted?" \
        "gas, luminosity" "Local Group dwarfs" "UNDECIDED: 5 of 8" "2026-12-12" "PAPER4-SEED.md; data/seed_gas.txt"
"""
import io
import re
import sys

VERDICTS = ('HOLDS', 'FAILS', 'UNDECIDED', 'POWER-LIMITED', 'RETRACTED', 'CORRECTED', 'OPEN', 'NOT RUN', 'STOPPED',
            'MEASURED', 'DO NOT REDO')
PATH = 'IDEA-INDEX.md'


def main():
    if len(sys.argv) != 8:
        print(__doc__)
        return 2
    group, fields = sys.argv[1], [x.strip().replace('|', '/') for x in sys.argv[2:8]]
    assert all('\n' not in x and '\t' not in x for x in fields), 'one line per field'
    assert fields[3].startswith(VERDICTS), f"the verdict starts with one of {VERDICTS}"
    assert re.fullmatch(r'(\d{4}-\d{2}-\d{2})?', fields[4]), 'date as YYYY-MM-DD or empty'
    s = io.open(PATH, encoding='utf-8', newline='').read()
    assert '\r\n' not in s
    m = re.search(r'^## ' + re.escape(group) + r' \((\d+)\)\n', s, re.M)
    assert m, f"no group {group} in {PATH}"
    nxt = s.find('\n## ', m.end())
    end = len(s) if nxt < 0 else nxt + 1
    body = s[m.end():end].rstrip('\n')
    row = '| ' + ' | '.join(fields) + ' |'
    assert row not in body, 'this row is already there'
    head = f"## {group} ({int(m.group(1)) + 1})\n"
    s = s[:m.start()] + head + body + '\n' + row + '\n' + ('\n' if nxt >= 0 else '') + s[end:]
    tot = re.search(r'^Rows: (\d+) in', s, re.M)
    s = s[:tot.start(1)] + str(int(tot.group(1)) + 1) + s[tot.end(1):]
    io.open(PATH, 'w', encoding='utf-8', newline='').write(s)
    print(f"added to {group}: {row[:110]}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
