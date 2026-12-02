"""Build the single-file offline browser application deterministically."""
from pathlib import Path
R=Path(__file__).resolve().parent
s=(R/'explorer/template.html').read_text(encoding='utf-8');js=(R/'explorer/engine.js').read_text(encoding='utf-8')
assert s.count('/* ENGINE_INSERT */')==1 and '</script' not in js.lower()
(R/'Recovery_Frontier_Explorer.html').write_text(s.replace('/* ENGINE_INSERT */',js),encoding='utf-8',newline='\n')
