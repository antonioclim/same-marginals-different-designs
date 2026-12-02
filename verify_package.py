from pathlib import Path
import hashlib,sys
p=Path(__file__).resolve().parent
seen=set()
for row in (p/'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
    h,name=row.split('  ',1); f=p/name
    if name in seen or p not in f.resolve().parents or not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest()!=h:
        raise SystemExit('FAIL '+name)
    seen.add(name)
actual={f.relative_to(p).as_posix() for f in p.rglob('*') if f.is_file() and f.relative_to(p).as_posix()!='SHA256SUMS.txt' and '__pycache__' not in f.parts}
if actual!=seen:raise SystemExit('Unexpected or missing files: '+str(actual^seen))
print(f'PASS: {len(seen)} SHA-256 entries.')
