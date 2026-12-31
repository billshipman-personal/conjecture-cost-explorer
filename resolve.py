#!/usr/bin/env python3
"""
Resolve Claude Conjectures accessions to real data volumes.

Reads the public catalog at conjectures.claude.com, extracts every data
accession, asks ENA how large each dataset actually is, and writes a single
catalog.json with per-conjecture cost estimates.

Resumable: every API response is cached on disk, so interrupting and
re-running costs nothing. Safe to stop at any time.

Usage:
    python3 resolve.py fetch-catalog     # download the 270 conjecture pages
    python3 resolve.py resolve           # query ENA for sizes (resumable)
    python3 resolve.py build             # emit catalog.json for the viewer
    python3 resolve.py all               # all three in order
"""
import argparse, json, os, re, sys, time, urllib.error, urllib.parse, urllib.request
from collections import defaultdict

SITE = 'https://conjectures.claude.com'
ENA = 'https://www.ebi.ac.uk/ena/portal/api/filereport'
NCBI = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'
CHECKED = {}
UA = 'conjecture-cost-resolver/1.0 (open-source research tool)'
HERE = os.path.dirname(os.path.abspath(__file__))
PAGES, CACHE = os.path.join(HERE, 'pages'), os.path.join(HERE, 'cache')

# Accession patterns. Order matters: specific before generic.
PATTERNS = [
    ('run',        r'\b(?:SRR|ERR|DRR)\d{5,}\b'),
    ('project',    r'\b(?:PRJNA|PRJEB|PRJDB)\d+\b'),
    ('study',      r'\b(?:SRP|ERP|DRP)\d{5,}\b'),
    ('sample',     r'\b(?:SAMN|SAMEA|SAMD)\d+\b'),
    ('ena_asm',    r'\bERZ\d+\b'),
    ('assembly',   r'\b(?:GCA|GCF)_\d+\.\d+\b'),
    ('geo',        r'\bGSE\d+\b'),
    ('proteomics', r'\b(?:PXD\d+|MSV\d+)\b'),
]
# Rough per-unit fallbacks (bytes) for things with no size API.
FALLBACK = {
    'assembly':   5_000_000,       # a bacterial assembly, order of magnitude
    'ena_asm':    5_000_000,
    'geo':      500_000_000,       # a GEO series, highly variable
    'proteomics': 20_000_000_000,  # mass-spec repositories are big
}

def http(url, tries=4):
    req = urllib.request.Request(url, headers={'User-Agent': UA})
    for a in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=60) as fh:
                return fh.read().decode('utf-8', 'replace')
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):           # genuinely absent; don't retry
                return None
            if a == tries - 1: raise
        except Exception:
            if a == tries - 1: raise
        time.sleep(4 * (a + 1))
    return None

def cache_path(key):
    safe = re.sub(r'[^A-Za-z0-9._-]', '_', key)
    return os.path.join(CACHE, safe + '.json')

def cached(key, fn):
    """Fetch once, reuse forever. This is what makes the run resumable."""
    p = cache_path(key)
    if os.path.exists(p):
        try: return json.load(open(p))
        except Exception: pass
    val = fn()
    os.makedirs(CACHE, exist_ok=True)
    json.dump(val, open(p, 'w'))
    return val

# ---------- step 1: catalog ----------
def fetch_catalog():
    os.makedirs(PAGES, exist_ok=True)
    idx = json.loads(http(f'{SITE}/data/index.json'))
    json.dump(idx, open(os.path.join(HERE, 'index.json'), 'w'))
    todo = [c for c in idx['conjectures']
            if not os.path.exists(os.path.join(PAGES, f"{c['id']}.json"))]
    print(f"catalog: {len(idx['conjectures'])} conjectures, {len(todo)} to download")
    for i, c in enumerate(todo, 1):
        v = [x for x in c['versions'] if x['version'] == c['current_version']] or c['versions'][-1:]
        txt = http(f"{SITE}/data/{v[0]['path']}")
        if txt:
            open(os.path.join(PAGES, f"{c['id']}.json"), 'w').write(txt)
        if i % 25 == 0: print(f'  {i}/{len(todo)}')
        time.sleep(0.2)
    print('catalog: done')

def extract():
    """conjecture id -> {accession type: [accessions]}"""
    out = {}
    for fn in sorted(os.listdir(PAGES)):
        d = json.load(open(os.path.join(PAGES, fn)))
        blob = ' '.join(b.get('markdown', '') for b in d['body']['blocks']
                        if b.get('label') in ('data', 'evidence'))
        seen, found = set(), defaultdict(list)
        for kind, pat in PATTERNS:
            for m in re.findall(pat, blob):
                if m in seen: continue
                seen.add(m); found[kind].append(m)
        out[d['id']] = {k: sorted(v) for k, v in found.items()}
    return out

# ---------- step 2: sizes ----------
def ena(acc):
    q = urllib.parse.urlencode({
        'accession': acc, 'result': 'read_run', 'format': 'tsv',
        'fields': 'run_accession,fastq_bytes,read_count,base_count,'
                  'instrument_platform,library_strategy'})
    txt = http(f'{ENA}?{q}')
    if not txt or '\n' not in txt: return []
    head, *rows = [l.split('\t') for l in txt.strip().split('\n')]
    runs = []
    for r in rows:
        rec = dict(zip(head, r))
        b = rec.get('fastq_bytes', '') or '0'
        total = sum(int(x) for x in b.split(';') if x.isdigit())
        runs.append(dict(run=rec.get('run_accession', ''), bytes=total,
                         platform=rec.get('instrument_platform', ''),
                         strategy=rec.get('library_strategy', ''), src='ena'))
    return runs

def ncbi(accs, keep_all=False):
    """Fallback for runs ENA has no size for. ENA does not mirror all of SRA.

    With keep_all the query accession is a project/study, so every run the
    search returns is kept; otherwise only runs named in the query are.

    Returns {accession: record}. NOTE the sizes are not the same measure as
    ENA's: NCBI reports total_size, the SRA archive object, where ENA reports
    fastq_bytes, the gzipped FASTQ download. They are the same order of
    magnitude but not interchangeable, so each record is tagged src='ncbi'
    and the viewer says so rather than blending the two silently.
    """
    import xml.etree.ElementTree as ET
    out = {}
    accs = sorted(accs)
    for i in range(0, len(accs), 20):                 # 20 per round trip
        chunk = accs[i:i + 20]
        term = urllib.parse.quote(' OR '.join(chunk))
        js = http(f'{NCBI}/esearch.fcgi?db=sra&retmax=200&retmode=json'
                  f'&tool=conjecture-cost-resolver&term={term}')
        if not js: continue
        try: uids = json.loads(js)['esearchresult']['idlist']
        except Exception: continue
        if not uids: continue
        time.sleep(0.4)                                # stay under 3 req/s
        xml = http(f'{NCBI}/esummary.fcgi?db=sra&id=' + ','.join(uids) +
                   '&tool=conjecture-cost-resolver')
        if not xml: continue
        try: root = ET.fromstring(xml)
        except ET.ParseError: continue
        for ds in root.iter('DocSum'):
            items = {it.get('Name'): (it.text or '') for it in ds.findall('Item')}
            plat = strat = ''
            size = 0
            try:
                exp = ET.fromstring('<x>' + items.get('ExpXml', '') + '</x>')
                pl = exp.find('.//Platform')
                if pl is not None: plat = (pl.text or '').strip()
                st = exp.find('.//LIBRARY_STRATEGY')
                if st is not None: strat = (st.text or '').strip()
                stat = exp.find('.//Statistics')
                if stat is not None: size = int(stat.get('total_size') or 0)
            except ET.ParseError: pass
            try: runs = ET.fromstring('<x>' + items.get('Runs', '') + '</x>')
            except ET.ParseError: continue
            rl = runs.findall('Run')
            for r in rl:
                acc = r.get('acc') or ''
                if not keep_all and acc not in chunk: continue
                # total_size covers the whole experiment; split it evenly
                # across its runs rather than overstate each one.
                out[acc] = dict(run=acc, bytes=size // max(len(rl), 1),
                                platform=plat, strategy=strat, src='ncbi')
        time.sleep(0.4)
    return out

def resolve(limit=None):
    per = extract()
    json.dump(per, open(os.path.join(HERE, 'accessions.json'), 'w'), indent=1)
    # Projects and studies first: one call returns all their runs.
    groups, orphans = set(), set()
    for f in per.values():
        for k in ('project', 'study', 'sample'): groups.update(f.get(k, []))
        orphans.update(f.get('run', []))
    def run_batch(accs, label):
        """Fetch each accession once, caching as we go. Returns runs seen."""
        seen, t0 = set(), time.time()
        todo = len(accs)
        for i, acc in enumerate(sorted(accs), 1):
            was = os.path.exists(cache_path(acc))
            for r in cached(acc, lambda a=acc: ena(a)):
                seen.add(r['run'])
            if not was: time.sleep(0.4)
            if i % 50 == 0 or i == todo:
                print(f'  {label} {i}/{todo}  {time.time()-t0:.0f}s  '
                      f'({len(seen)} runs known)', flush=True)
        return seen

    if limit:
        run_batch(sorted(groups)[:limit], 'test')
        print('resolve: done (limited)'); return

    # Phase 1: groups. One call per project/study returns all of its runs.
    print(f'resolve phase 1: {len(groups)} projects/studies/samples')
    covered = run_batch(groups, 'groups')

    # Phase 2: only runs NOT already returned by some group above.
    rest = orphans - covered
    print(f'resolve phase 2: {len(orphans)} runs cited, {len(covered & orphans)} '
          f'already covered by their project, {len(rest)} left to query')
    run_batch(rest, 'runs')

    # Phase 3: NCBI fallback. ENA does not mirror all of SRA, so a cited run
    # can be perfectly valid and still have no ENA size. Ask NCBI for those
    # rather than leave them reading as 0 B, which looks like "free".
    still = set()
    for a in sorted(orphans):
        p = cache_path(a)
        if not os.path.exists(p): continue
        try: recs = json.load(open(p))
        except Exception: continue
        if not recs: still.add(a)
    # Groups ENA knows nothing about either; one search returns all their runs.
    blank_groups = set()
    for a in sorted(groups):
        p = cache_path(a)
        if not os.path.exists(p): continue
        try: recs = json.load(open(p))
        except Exception: continue
        if not recs: blank_groups.add(a)

    checked_path = os.path.join(HERE, 'ncbi_checked.json')
    checked = {}
    if os.path.exists(checked_path):
        try: checked = json.load(open(checked_path))
        except Exception: checked = {}

    if still:
        print(f'resolve phase 3: {len(still)} runs have no ENA size, trying NCBI')
        got = cached('_ncbi_fallback', lambda: ncbi(still))
        for acc, rec in got.items():
            json.dump([rec], open(cache_path(acc), 'w'))
        miss = sorted(still - set(got))
        for a in still: checked[a] = 1 if a in got else 0
        print(f'  NCBI resolved {len(got)}/{len(still)}'
              + (f'; still unknown: {", ".join(miss[:8])}' if miss else ''))
    if blank_groups:
        print(f'resolve phase 3b: {len(blank_groups)} projects/studies have no '
              f'ENA runs, trying NCBI')
        for g in sorted(blank_groups):
            recs = cached('_ncbi_grp_' + g, lambda g=g: list(ncbi([g], True).values()))
            if recs: json.dump(recs, open(cache_path(g), 'w'))
            checked[g] = len(recs)
            print(f'  {g}: {len(recs)} runs'
                  + ('  (no SRA reads - assembly/other project)' if not recs else ''),
                  flush=True)
    json.dump(checked, open(checked_path, 'w'), indent=1)
    print('resolve: done')

# ---------- step 3: build ----------
def human(n):
    for u in ('B', 'KB', 'MB', 'GB', 'TB'):
        if n < 1024 or u == 'TB': return f'{n:.1f} {u}' if u != 'B' else f'{int(n)} B'
        n /= 1024

def tier(b, has_proteomics):
    if has_proteomics: return 'wet-lab / specialist'
    if b == 0:               return 'laptop (assemblies only)'
    if b < 5e9:              return 'laptop'
    if b < 1e11:             return 'workstation'
    return 'cluster'

def build():
    _cp = os.path.join(HERE, 'ncbi_checked.json')
    global CHECKED
    try: CHECKED = json.load(open(_cp))
    except Exception: CHECKED = {}
    per = json.load(open(os.path.join(HERE, 'accessions.json')))
    idx = json.load(open(os.path.join(HERE, 'index.json')))
    meta = {c['id']: c for c in idx['conjectures']}
    secs = {s['id']: s['title'] for s in idx['collections'][0]['body']['sections']}
    out = []
    # One global map run -> record, assembled from every cached response.
    runmap = {}
    for fn in os.listdir(CACHE) if os.path.isdir(CACHE) else []:
        try: recs = json.load(open(os.path.join(CACHE, fn)))
        except Exception: continue
        # Most cache files are a list of run records, but the NCBI fallback
        # stores {accession: record}; accept either rather than crash on one.
        if isinstance(recs, dict): recs = list(recs.values())
        if not isinstance(recs, list): continue
        for r in recs:
            if isinstance(r, dict) and r.get('run'):
                runmap.setdefault(r['run'], r)

    for cid, found in per.items():
        # FLOOR: only the runs the conjecture actually names.
        cited = [runmap[a] for a in found.get('run', []) if a in runmap]
        # CEILING: every run in every project/study it cites, plus named runs.
        whole, seen = list(cited), {r['run'] for r in cited}
        for k in ('project', 'study', 'sample'):
            for a in found.get(k, []):
                if not os.path.exists(cache_path(a)): continue
                for r in json.load(open(cache_path(a))):
                    if r['run'] not in seen:
                        seen.add(r['run']); whole.append(r)
        runs = cited if cited else whole      # tier on the floor where we have one
        seq_bytes = sum(r['bytes'] for r in runs)
        ceil_bytes = sum(r['bytes'] for r in whole)
        est = sum(len(found.get(k, [])) * v for k, v in FALLBACK.items())
        n_ncbi = sum(1 for r in runs if r.get('src') == 'ncbi')
        # Unknown means "never got an answer", not "answered zero". A run is
        # answered if it is in runmap; a project/study is answered if its own
        # lookup returned, even empty (an assembly-only project really has no
        # reads). Projects never appear in runmap, so they need the file test.
        def answered(a, is_group):
            if a in runmap: return True
            if CHECKED.get(a) is not None: return True
            return is_group and os.path.exists(cache_path(a))
        unknown = [a for a in found.get('run', []) if not answered(a, False)]
        unknown += [a for k in ('project', 'study')
                    for a in found.get(k, []) if not answered(a, True)]
        plats = sorted({r['platform'] for r in runs if r['platform']})
        strats = sorted({r['strategy'] for r in runs if r['strategy']})
        d = json.load(open(os.path.join(PAGES, f'{cid}.json')))
        b = d['body']
        out.append(dict(
            id=cid, title=b['title'], claim=b['card']['text'],
            section=secs.get(meta[cid]['section'], meta[cid]['section']),
            status=d['status'], topics=b['topics'][:8],
            url=f'{SITE}/genome-gazing/{cid}',
            runs_resolved=len(runs), runs_in_projects=len(whole),
            seq_bytes=seq_bytes, seq_human=human(seq_bytes),
            ceiling_bytes=ceil_bytes + est, ceiling_human=human(ceil_bytes + est),
            est_other_bytes=est,
            total_bytes=seq_bytes + est, total_human=human(seq_bytes + est),
            platforms=plats, strategies=strats,
            counts={k: len(v) for k, v in found.items()},
            runs_from_ncbi=n_ncbi, unknown_accessions=len(unknown),
            tier=tier(seq_bytes + est, bool(found.get('proteomics'))),
        ))
    out.sort(key=lambda r: r['total_bytes'])
    payload = dict(generated=time.strftime('%Y-%m-%d'), n=len(out), conjectures=out)
    json.dump(payload, open(os.path.join(HERE, 'catalog.json'), 'w'), indent=1)
    # Also emit JS so index.html works when opened directly from disk
    # (fetch() refuses file:// URLs, so a plain double-click would show nothing).
    with open(os.path.join(HERE, 'catalog.js'), 'w') as fh:
        fh.write('window.CATALOG = ')
        json.dump(payload, fh)
        fh.write(';\n')
    print(f'build: wrote catalog.json + catalog.js ({len(out)} conjectures)')
    return out

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('step', choices=['fetch-catalog', 'resolve', 'build', 'all'])
    ap.add_argument('--limit', type=int, help='cap accessions resolved (for testing)')
    a = ap.parse_args()
    if a.step in ('fetch-catalog', 'all'): fetch_catalog()
    if a.step in ('resolve', 'all'):       resolve(a.limit)
    if a.step in ('build', 'all'):         build()
