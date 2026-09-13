#!/usr/bin/env python3
"""Fetch/verify the public data and numeric evidence asset. No fitting or installation."""
from pathlib import Path, PurePosixPath
import argparse,csv,hashlib,json,shutil,tempfile,urllib.request,zipfile
ROOT=Path(__file__).resolve().parent
def h(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def destination(name):
 target=ROOT/name
 if not target.resolve().is_relative_to(ROOT):raise SystemExit('Extraction destination escapes replication root: '+name)
 for parent in (target,*target.parents):
  if parent==ROOT:break
  if parent.is_symlink():raise SystemExit('Symlink destination refused: '+name)
 return target
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--archive',type=Path,help='Use an already downloaded ZIP instead of the release URL.')
p.add_argument('--url',help='Mirror URL; the pinned SHA256 must still match.')
a=p.parse_args();pin=json.loads((ROOT/'asset.json').read_text())
with tempfile.TemporaryDirectory(prefix='bcgpsm-public-') as tmp:
 archive=a.archive.resolve() if a.archive else Path(tmp)/pin['filename']
 if not a.archive:
  print('Downloading',a.url or pin['url'],flush=True)
  with urllib.request.urlopen(a.url or pin['url'],timeout=60) as src,archive.open('wb') as dst:shutil.copyfileobj(src,dst)
 if h(archive)!=pin['sha256']:raise SystemExit('Archive SHA256 mismatch; nothing extracted.')
 with zipfile.ZipFile(archive) as z:
  names=z.namelist()
  if len(names)!=len(set(names)):raise SystemExit('Duplicate ZIP member')
  for name in names:
   q=PurePosixPath(name)
   if q.is_absolute() or '..' in q.parts or '\\' in name or ':' in name:raise SystemExit('Unsafe ZIP member')
   member=z.getinfo(name)
   if (member.external_attr>>16)&0o170000==0o120000:raise SystemExit('ZIP symlink refused')
  manifest=z.read('PUBLIC_EVIDENCE_MANIFEST.csv')
  if hashlib.sha256(manifest).hexdigest()!=pin['manifest_sha256']:raise SystemExit('Manifest SHA256 mismatch')
  manifest_target=destination('PUBLIC_EVIDENCE_MANIFEST.csv')
  if manifest_target.exists() and manifest_target.read_bytes()!=manifest:raise SystemExit('Existing public manifest differs; preserve it and use a clean replication copy.')
  rows=list(csv.DictReader(manifest.decode().splitlines()))
  if set(names)!={'PUBLIC_EVIDENCE_MANIFEST.csv'}|{r['path'] for r in rows}:raise SystemExit('Unexpected asset members')
  for r in rows:
   data=z.read(r['path'])
   if len(data)!=int(r['bytes']) or hashlib.sha256(data).hexdigest()!=r['sha256']:raise SystemExit('Member mismatch: '+r['path'])
   target=destination(r['path'])
   if target.exists() and h(target)!=r['sha256']:raise SystemExit('Existing file differs; preserve it and use a clean replication copy: '+r['path'])
  for r in rows:
   target=destination(r['path']);target.parent.mkdir(parents=True,exist_ok=True)
   if not target.exists():
    with z.open(r['path']) as src,target.open('wb') as dst:shutil.copyfileobj(src,dst)
  if not manifest_target.exists():manifest_target.write_bytes(manifest)
print('Verified and prepared',len(rows),'public asset files. Next: Rscript replication/run.R mode=reviewer')
