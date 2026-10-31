#!/usr/bin/env python3
"""Extract two CellML-generated BR77 functions from a saved page or text.

The output is used only as an external validation reference. A digest check
will reject a changed or incomplete source instead of silently accepting it.
"""
import hashlib
from html.parser import HTMLParser
from pathlib import Path
import sys
import textwrap

EXPECTED = 'c9fc4b69ccddf497c77fd3f0da50afc513a39d21da8f036a2b257fc108c45c9e'
text = Path(sys.argv[1]).read_text(errors='replace')
if '<html' in text.lower():
    class TextExtractor(HTMLParser):
        def __init__(self):
            super().__init__()
            self.parts = []
        def handle_data(self, data):
            self.parts.append(data)
    parser = TextExtractor()
    parser.feed(text)
    text = ''.join(parser.parts)
lines = text.splitlines(keepends=True)
start = next(i for i, line in enumerate(lines) if line.strip() == 'def initConsts():')
end = next(i for i, line in enumerate(lines[start:], start) if line.strip().startswith('def computeAlgebraic('))
code = textwrap.dedent(''.join(lines[start:end])).rstrip()
header = '''# CellML generated reference from Physiome c1, changeset cb090c96a2ce.
from math import *
from numpy import *
sizeStates = 8
sizeAlgebraic = 18
sizeConstants = 10

def custom_piecewise(cases):
    return select(cases[0::2], cases[1::2])

'''
result = (header + code + '\n').encode()
digest = hashlib.sha256(result).hexdigest()
if digest != EXPECTED:
    raise SystemExit(f'generated code has an unexpected digest: {digest}')
Path(sys.argv[2]).write_bytes(result)
print(f'validated extracted reference sha256={digest}')
