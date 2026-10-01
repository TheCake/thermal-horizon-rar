# -*- coding: utf-8 -*-
"""fetch_tectonic.py -- the MNRAS LaTeX toolchain fetch (documented
per the data-chain rule: every external input has a fetch script with
pinned provenance).

Fetched 2026-10-01 for the Paper 1 MNRAS conversion
(calcs/convert_p1_mnras.py):

1. Tectonic 0.17.0, single-binary XeTeX engine (immutable GitHub
   release asset):
   https://github.com/tectonic-typesetting/tectonic/releases/download/tectonic%400.17.0/tectonic-0.17.0-x86_64-pc-windows-msvc.zip
   sha256 f61ce51f0b0ade1015b7de7ef368541c5424e9756ecbd0d7af97d6d48030845f

2. The MNRAS class (mnras.cls v3.2 + mnras.bst), from CTAN:
   https://mirrors.ctan.org/macros/latex/contrib/mnras.zip
   sha256 9d453e272a47648b4418b76577c82c331c0a1499a2a620676d3997f5104adf82
   (CTAN zips change when the package updates; a future mismatch
   means a NEWER mnras release, not corruption -- re-verify and
   re-pin. The cls/bst actually used are committed in papers/mnras/.)

Run: py calcs/fetch_tectonic.py [target_dir]   (default tools/tex/)
Then: TECTONIC=<target>/tectonic.exe py -X utf8 calcs/convert_p1_mnras.py
"""
import hashlib, io, os, sys, urllib.request, zipfile

PINS = {
    'tectonic.zip': (
        'https://github.com/tectonic-typesetting/tectonic/releases/'
        'download/tectonic%400.17.0/'
        'tectonic-0.17.0-x86_64-pc-windows-msvc.zip',
        'f61ce51f0b0ade1015b7de7ef368541c5424e9756ecbd0d7af97d6d48030845f',
        True),   # immutable
    'mnras.zip': (
        'https://mirrors.ctan.org/macros/latex/contrib/mnras.zip',
        '9d453e272a47648b4418b76577c82c331c0a1499a2a620676d3997f5104adf82',
        False),  # CTAN rolling
}

def main():
    tgt = sys.argv[1] if len(sys.argv) > 1 else 'tools/tex'
    os.makedirs(tgt, exist_ok=True)
    for name, (url, sha, hard) in PINS.items():
        print(f'fetching {name} ...')
        raw = urllib.request.urlopen(url, timeout=120).read()
        got = hashlib.sha256(raw).hexdigest()
        ok = got == sha
        print(f'  sha256 {got} -> '
              f'{"PIN MATCH" if ok else "PIN MISMATCH"}')
        if not ok and hard:
            sys.exit(f'ABORT: immutable asset {name} failed its pin')
        if not ok:
            print('  (CTAN package updated since 2026-10-01; '
                  're-verify contents, then re-pin here)')
        zipfile.ZipFile(io.BytesIO(raw)).extractall(tgt)
    print(f'done -> {tgt}')

if __name__ == '__main__':
    main()
