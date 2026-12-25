#!/usr/bin/env python3
"""Run before quarto render (make -C doc manual does): doc/examples/out/NAME.txt -> _examples/NAME.md (a code block),
included by the chapters with {{< include _examples/NAME.md >}}. The .txt files are written
by doc/examples/run_examples.sh, so the manual shows what the current build prints."""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', 'examples', 'out')
DST = os.path.join(HERE, '_examples')
os.makedirs(DST, exist_ok=True)
for name in sorted(os.listdir(SRC)):
    if not name.endswith('.txt'):
        continue
    text = open(os.path.join(SRC, name)).read().expandtabs()
    assert '````' not in text, name
    with open(os.path.join(DST, name[:-4] + '.md'), 'w') as f:
        f.write('````{.text}\n' + text.rstrip('\n') + '\n````\n')
