"""Clean Windows installation. Only archives matching the pinned hashes are used."""
import time, urllib.error, http.client
import os, sys, hashlib, json, shutil, subprocess, zipfile, urllib.request
from pathlib import Path

root = Path(__file__).resolve().parent
os.chdir(root)
run = lambda *args: subprocess.run(args, check=True)
if sys.version_info[:2] != (3,12) or os.name != 'nt':
    sys.exit('Use 64-bit Windows Python 3.12')
cache = Path(os.environ.get('ARCHIVES', 'work/downloads')).resolve()
cache.mkdir(exist_ok=True,parents=True)
tmp = root/'work/tmp'
tmp.mkdir(exist_ok=True,parents=True)
os.environ.update(TEMP=str(tmp), TMP=str(tmp), TMPDIR=str(tmp), R_LIBS_USER='NULL', R_LIBS_SITE='NULL')
env = root/'environments'
if env.exists() or Path('.venv').exists():
    sys.exit('Use a fresh checkout with no environments or .venv')
if sys.argv[1:] not in ([],['--offline'],['--render-only']):
    sys.exit('Use install.py [--offline | --render-only]')
offline = '--offline' in sys.argv
if offline and not all(os.environ.get(k) for k in ('ARCHIVES','WHEELS')):
    sys.exit('Set ARCHIVES and WHEELS for offline recovery')
lock = json.loads(Path('archives.json' if offline else 'network.json').read_text())
if len(lock)!=85 or set(lock)!=set(json.loads(Path('archives.json').read_text())):
    sys.exit('Archive inventory mismatch')
render_only = '--render-only' in sys.argv
if render_only:
    lock={k:v for k,v in lock.items() if k.startswith(('quarto-','LibreOfficePortable_'))}
def download(url, part):
    # Keep the archive path and digest fixed across CRAN mirrors.
    from urllib.parse import urlsplit
    parsed = urlsplit(url)
    sources = [url]
    if parsed.hostname in ('cloud.r-project.org', 'cran.r-project.org'):
        sources.extend('https://' + host + parsed.path for host in (
            'cran.rstudio.com', 'cran.stat.auckland.ac.nz', 'cran.ma.imperial.ac.uk'
        ))
    elif parsed.hostname == 'bioconductor.posit.co':
        sources = ['https://bioconductor.statistik.tu-dortmund.de' + parsed.path,
                   'https://bioconductor.org' + parsed.path, url]
    else:
        sources *= 3
    for attempt, source in enumerate(sources):
        if attempt:
            print('Retrying from', urlsplit(source).hostname, flush=True)
            time.sleep(3 ** attempt)
        try:
            with urllib.request.urlopen(source, timeout=180) as stream, part.open('wb') as out:
                shutil.copyfileobj(stream, out)
            return
        except (urllib.error.URLError, TimeoutError, ConnectionError, http.client.IncompleteRead) as exc:
            print('Transfer failed:', str(exc), flush=True)
            if attempt == len(sources) - 1:
                raise


for name,(digest,url) in lock.items():
    f = cache/name
    if not f.exists():
        if offline: sys.exit('Missing offline archive: '+name)
        print('Downloading',name,flush=True)
        import tempfile
        with tempfile.TemporaryDirectory(dir=cache) as stage:
            part=Path(stage)/name
            download(url, part)
            with part.open('rb') as stream:
                if hashlib.file_digest(stream,'sha256').hexdigest()!=digest:
                    sys.exit('Downloaded archive checksum mismatch: '+name)
            part.rename(f)
    with f.open('rb') as stream:
        if hashlib.file_digest(stream,'sha256').hexdigest()!=digest:
            sys.exit('Archive checksum mismatch: '+name)
run(sys.executable,'-m','venv','.venv')
pip = ['.venv/Scripts/python.exe','-m','pip','install','--disable-pip-version-check','--require-hashes','--only-binary=:all:','-r','requirements.txt']
if 'WHEELS' in os.environ:
    pip += ['--no-index','--find-links',os.environ['WHEELS']]
run(*pip)
modern = env/'modern'
lib = modern/'library'
lib.mkdir(parents=True)
for name in lock:
    if name.endswith('.zip'):
        target = env/'workflow/runtime' if name.startswith('quarto-') else env/'tools' if name.startswith('innoextract-') else lib
        with zipfile.ZipFile(cache/name) as z:
            z.extractall(target)
if not render_only:
    run(env/'tools/innoextract.exe','--silent','--output-dir',modern/'runtime',cache/'R-4.6.1-win.exe')
    r = modern/'runtime/app/bin/Rscript.exe'
    for prefix in ['KEGGREST','GO.db','org.Mm.eg.db']:
        archive = next(cache/n for n in lock if n.startswith(prefix+'_'))
        run(r,'--vanilla','-e',".libPaths(c('environments/modern/library',.Library));install.packages(commandArgs(TRUE)[1],lib=.libPaths()[1],repos=NULL,type='source')",archive)
    run(r,'--vanilla','versions.R')
seven = shutil.which('7z.exe') or r'C:\Program Files\7-Zip\7z.exe'
run(seven,'x','-y','-bso0','-o'+str(env/'thesis/runtime'),next(cache/n for n in lock if n.endswith('.paf.exe')))
run(env/'thesis/runtime/App/libreoffice/program/python.exe','-B','-c','import uno')
print('Installation verified')
