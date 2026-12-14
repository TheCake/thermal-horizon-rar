# -*- coding: utf-8 -*-
"""Readers of the outputs of stage 4QE (correction 27, 2026-12-14: the pair velocities recomputed with the turn
of the east/north axes between the two stars removed).

Shared by data/corr27_gates.py and by the suites whose needles that correction advanced
(data/review40_gates.py), so that every needle on a recomputed number is read from the output that carries it
and is typed nowhere.  This module checks nothing itself and prints nothing.

The outputs (all under data/):
  stage4qe_modelfree.txt   model-free statistics and the census          table  ID | line | quantity | as printed |
  stage4qe_extra.txt       numbers that had been hand arithmetic                reproduced, switch off | corrected | note
  stage4qe_reads.txt       reads from stored cell log-probabilities      rows   ID | Lnn | printed: .. | switch off: ..
  stage4qe_gpu_reads.txt   the older-rule refits and the model side             | corrected: .. | ..
  stage4qe_second.txt      the independent second derivation             free text
  stage4qe_reads_c20.txt   the STRATIFIED reads with the noise term of the model's selection ceiling at 2.0 sigma
                           (calcs/stage4qe_reads.py with S4QE_STRATA=c20).  A row that rests on the strata tables
                           carries five columns there; "2.0, corrected" is the value for the paper.  While that
                           output does not exist, c20() raises Waiting, and a suite reports the check as failed
                           with the message WAIT.

For tests only: the environment variable CORR27_C20 names another file to be read in place of
data/stage4qe_reads_c20.txt.
"""
import io, os, re
from decimal import Decimal, ROUND_HALF_UP

HERE = os.path.dirname(os.path.abspath(__file__))
F_MF, F_EX, F_RD, F_GP, F_SC = ("stage4qe_modelfree.txt", "stage4qe_extra.txt", "stage4qe_reads.txt",
                                "stage4qe_gpu_reads.txt", "stage4qe_second.txt")
OUTPUTS = (F_MF, F_RD, F_EX, F_SC, F_GP)                 # the five outputs every suite may read now
F_C20 = "stage4qe_reads_c20.txt"
WAIT = "waiting for data/stage4qe_reads_c20.txt"
C20_LABEL = "2.0, corrected"                              # the column of that output that goes into the paper
C20_OLD_LABEL = "1.4142, corrected"                       # the column the paper printed before that output
CELL = ("simple 31", "simple 101", "BE 31", "BE 101")


class Waiting(Exception):
    """data/stage4qe_reads_c20.txt does not exist yet."""


def path(name):
    if name == F_C20 and os.environ.get("CORR27_C20"):
        return os.environ["CORR27_C20"]
    return os.path.join(HERE, name)


_TEXT = {}
def text(name):
    if name not in _TEXT:
        _TEXT[name] = io.open(path(name), encoding="utf-8").read()
    return _TEXT[name]


def have_c20():
    return os.path.isfile(path(F_C20))


# ------------------------------------------------------------------ the tables of the model-free and extra parts
def table(name):
    """Rows 'ID | line | quantity | as printed | reproduced, switch off | corrected | note' as dictionaries."""
    out = []
    for l in text(name).splitlines():
        if not re.match(r"(P\d\d[a-z]?(, P\d\d[a-z]?)*|information) \| ", l):
            continue
        p = [x.strip() for x in l.split(" | ")]
        if len(p) < 6:
            continue
        out.append(dict(id=p[0], line=p[1], quantity=p[2], printed=p[3], off=p[4], cor=p[5],
                        note=" | ".join(p[6:])))
    return out


def tab(name, pid, quantity):
    """The one row of a table with this ID and exactly this quantity."""
    c = [r for r in table(name) if r["id"] == pid and r["quantity"] == quantity]
    assert len(c) == 1, (name, pid, quantity, len(c))
    return c[0]


def mf(pid, quantity):
    return tab(F_MF, pid, quantity)


def ex(pid, quantity):
    return tab(F_EX, pid, quantity)


# ------------------------------------------------------------------------------------- the rows of the two reads
def row(name, pid):
    """The one row 'ID | Lnn | label: value | ...' of an output, as {label: value}; the first use of a label counts."""
    c = [l for l in text(name).splitlines() if l.startswith(pid + " | ")]
    assert len(c) == 1, (name, pid, len(c))
    out = {}
    for part in c[0].split(" | ")[2:]:
        if ": " in part:
            k, v = part.split(": ", 1)
            v = re.sub(r" \[(reproduced|NOT REPRODUCED)\]$", "", v.strip())
            out.setdefault(k.strip(), v)
    return out


def cor(name, pid):
    """The corrected value of a row of the full-sample reads, in the plain characters of the output."""
    r = row(name, pid)
    for k in ("corrected", "corrected (present model)"):
        if k in r:
            return r[k]
    raise KeyError((name, pid, sorted(r)))


def c20(pid, label=C20_LABEL):
    """The value for the paper of a stratified row: column '2.0, corrected' of data/stage4qe_reads_c20.txt."""
    if not have_c20():
        raise Waiting(WAIT)
    r = row(F_C20, pid)
    if label not in r:
        raise KeyError(f"row {pid} of data/{F_C20} has no column '{label}': it is not a stratified row")
    if r[label].startswith("WITHHELD"):
        raise ValueError(f"row {pid} of data/{F_C20}: {r[label]}")
    return r[label]


# ------------------------------------------------------------------- the lines in the form of stage 12A's result
def one(name, pred, what):
    c = [l.strip() for l in text(name).splitlines() if pred(l.strip())]
    assert len(c) == 1, (name, what, len(c))
    return c[0]


def cells(tag, key, name=F_GP):
    """{cell: (amplitude, margin over Newton)} of the line '[older|newer] key ...': both rules on corrected velocities."""
    l = one(name, lambda l: l.startswith(f"[{tag}] {key}"), (tag, key))
    out = {}
    for c in CELL:
        m = re.search(re.escape(c) + r" (-?[0-9.]+)/([+-][0-9.]+)", l)
        out[c] = (m.group(1), m.group(2))
    return out


# -------------------------------------------------------------------------------------------- forms of a number
def rnd(s, d):
    """The decimal string s rounded half up to d decimals (a string; a leading '+' is dropped)."""
    return str(Decimal(str(s).replace("+", "")).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP))


def dash(s):
    """Plain characters of an output -> the paper's: an en dash between two numbers, a minus sign before one."""
    s = re.sub(r"(?<=[0-9%])-(?=[0-9])", "–", s)
    return re.sub(r"(?<![0-9A-Za-z])-(?=[0-9])", "−", s)


def to_dash(s):
    """'0.061 to 0.073' -> '0.061–0.073'."""
    return dash(s.replace(" to ", "-"))


SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
def sci(s):
    """'1e-05' -> '1 × 10⁻⁵' (the mantissa as the output prints it)."""
    m = re.fullmatch(r"([0-9.]+)e([+-]?)0*([0-9]+)", s.strip())
    return f"{m.group(1)} × 10{(m.group(2).replace('+', '') + m.group(3)).translate(SUP)}"


WORDS = ("zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen "
         "seventeen eighteen nineteen twenty twenty-one twenty-two twenty-three twenty-four twenty-five twenty-six "
         "twenty-seven twenty-eight twenty-nine thirty").split()
def word(n):
    return WORDS[int(n)]


def lo_hi(vals, d):
    """Smallest and largest of the decimal strings, each rounded half up to d decimals."""
    v = sorted(vals, key=float)
    return rnd(v[0], d), rnd(v[-1], d)
