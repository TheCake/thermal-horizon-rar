"""WB1, the rehearsal set k (rulings Q): the identity gate of its tables
against the forecast set h.

Set k is built by calcs/dr4_wb1_real.sh in its k mode: the 36 nested ids
k<H>w<W>rnp<P> (tags wb1k...) with the grids of the real tables (twelve noise
factors 0.9 ... 16.5, six companion-scale nodes 0.25 ... 1.4) on a stand-in
pull A that carries the forecast errors. The forecast id of the same
H, W, P (tag wb1h<H>w<W>rnp<P>, calcs/dr4_wb1.sh) has ten noise factors
(0.9 ... 8.4) and four scale nodes (0.25 ... 0.7). The grids of k append
nodes at the END of both axes (noise factors 11.8, 16.5 after 8.4; scale
nodes 1.0, 1.4 after 0.7), and the fit script computes every cell from the
same deviates, drawn before the loops over the grids (no draw inside them),
so by construction

    STD_k[:, :, :, :, :10, :4] == STD_h     and     lpp_k[:, :, :, :, :10, :4] == lpp_h

bit for bit (axis 4 = noise factor, axis 5 = companion scale). This program
checks that for each of the 36 ids: the hash (SHA-256 of the dtype, the
shape and the bytes) of each restricted array against that of the forecast
array, and the noise-factor axis of the npz (FPM) against the forecast's
plus 11.8, 16.5. It also requires every id of k to be done by the queue's own
state rule (data/dr4_wb1_k.log). PASS only if all 36 ids are done and equal
in both arrays.

Usage (repository root):
  py -X utf8 calcs/dr4_wb1_k_identity.py
      writes data/dr4_wb1_k_identity.txt (refuses if it exists); exit 0 on
      PASS, 1 on FAIL
Reads only model tables (no data of any pair); no fit.
"""
import hashlib
import io
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_wb1_real_queue as Q                                  # noqa: E402

OUT = 'data/dr4_wb1_k_identity.txt'
LOG = 'data/dr4_wb1_k.log'
HS, WS, POPS = ('674', '730'), ('10', '15', '20'), ('31', '101', '202', '303', '404', '505')
NF_H, NK_H = 10, 4
FPM_ADD = [11.8, 16.5]


def sha_arr(a):
    a = np.ascontiguousarray(a)
    return hashlib.sha256(a.dtype.str.encode() + str(a.shape).encode()
                          + a.tobytes()).hexdigest()


def env_of():
    """the grids the queue sets for a k id, as far as the shapes need them"""
    return dict(WB1_NODES='0,0.8,1', WB1_FPMLOW='0.9', WB1_FPMX='4.2,6.0,8.4,11.8,16.5',
                WB1_WSX='', WB1_FCOMP='fine')


def main():
    if os.path.exists(OUT):
        raise SystemExit(f'{OUT} exists; nothing is overwritten')
    t0 = time.time()
    std_k, lpp_k = Q.shapes_from_env(env_of(), kw=Q.KW6)
    std_h, lpp_h = Q.shapes_from_env(dict(env_of(), WB1_FPMX='4.2,6.0,8.4'), kw=Q.KW4)
    assert std_k[4] == NF_H + 2 and std_k[5] == NK_H + 2 and std_h[4] == NF_H and std_h[5] == NK_H
    out = [f"WB1, set k (rulings Q): its tables restricted to the first {NF_H} noise factors "
           f"and the first {NK_H} companion-scale nodes against the forecast set h, bit for bit "
           f"({time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())})",
           f"k: STD {std_k}, lpp {lpp_k} (calcs/dr4_wb1_real.sh k, calcs/dr4_wb1_real_run.py); "
           f"h: STD {std_h}, lpp {lpp_h} (calcs/dr4_wb1.sh); restriction [:, :, :, :, :{NF_H}, "
           f":{NK_H}] (axis 4 noise factor, axis 5 companion scale); hash = SHA-256 of dtype, "
           f"shape and bytes",
           "id | state (data/dr4_wb1_k.log) | STD restricted k / h | lpp restricted k / h | FPM axis | verdict"]
    n_ok = 0
    n = 0
    for h in HS:
        for w in WS:
            for p in POPS:
                n += 1
                qid = f'k{h}w{w}rnp{p}'
                tk, th = f'wb1k{h}w{w}rnp{p}', f'wb1h{h}w{w}rnp{p}'
                st = Q.state(qid, tk, p, LOG, std_k, lpp_k)
                _, Tk, Lk = Q.files_of(tk, p)
                _, Th, Lh = Q.files_of(th, p)
                if st != 'done' or not all(os.path.exists(f) for f in (Th, Lh)):
                    out.append(f"{qid} | {st} | - | - | - | FAIL (not done, or a forecast "
                               f"file missing)")
                    continue
                zk, zh = np.load(Tk), np.load(Th)
                sk = sha_arr(zk['STD'][:, :, :, :, :NF_H, :NK_H])
                sh = sha_arr(zh['STD'])
                fpm_ok = ([float(x) for x in zh['FPM']] + FPM_ADD
                          == [float(x) for x in zk['FPM']])
                ak = np.load(Lk, mmap_mode='r')
                ah = np.load(Lh, mmap_mode='r')
                lk = sha_arr(ak[:, :, :, :, :NF_H, :NK_H])
                lh = sha_arr(ah)
                del ak, ah
                ok = sk == sh and lk == lh and fpm_ok and tuple(zh['STD'].shape) == std_h
                n_ok += ok
                out.append(f"{qid} | {st} | {sk} / {sh} | {lk} / {lh} | "
                           f"{'h + 11.8, 16.5' if fpm_ok else 'DIFFERS'} | "
                           f"{'EQUAL' if ok else 'FAIL'}")
    v = 'PASS' if n_ok == n == 36 else 'FAIL'
    out.append(f"{n_ok} of {n} ids equal in both arrays; {time.time() - t0:.0f} s")
    out.append(f"{v} (PASS = all 36 ids of k done and, restricted, equal bit for bit to the "
               f"forecast tables of the same id in STD and lpp)")
    txt = '\n'.join(out) + '\n'
    io.open(OUT, 'x', encoding='utf-8', newline='\n').write(txt)
    print(txt)
    sys.exit(0 if v == 'PASS' else 1)


if __name__ == '__main__':
    main()
