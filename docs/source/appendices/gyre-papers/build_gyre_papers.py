#!/usr/bin/env python
#
# Build the 'Papers Using GYRE' bibliography page
#
# The list of GYRE-using papers is kept in gyre-papers.txt (one
# SciX/ADS bibcode per line); citing papers that were reviewed and
# found *not* to use GYRE are kept in excluded.txt. This script has
# two modes:
#
#   ./build_gyre_papers.py
#
#     Fetch metadata for every paper in gyre-papers.txt from the
#     SciX/ADS API, and (re)write stats.inc, years.inc, top-cited.inc,
#     papers.inc and fig_gyre_papers.svg, which are included by
#     ../gyre-papers.rst.
#
#   ./build_gyre_papers.py --candidates
#
#     List papers citing the foundational GYRE papers that appear in
#     neither gyre-papers.txt nor excluded.txt, together with
#     full-text snippets mentioning GYRE, to help decide which file
#     each belongs in.
#
# An API token is read from the ADS_API_TOKEN or ADS_DEV_KEY
# environment variable, or from ~/.ads/dev_key.

# Imports

import argparse
import csv
import datetime
import html
import os
import re
import statistics
import subprocess
import sys
import unicodedata

import requests

# Settings

FOUNDATION_BIBCODES = [
    '2013MNRAS.435.3406T',  # Townsend & Teitler (2013)
    '2018MNRAS.475..879T',  # Townsend, Goldstein & Zweibel (2018)
    '2020ApJ...899..116G',  # Goldstein & Townsend (2020)
    '2023ApJ...945...43S',  # Sun, Townsend & Guo (2023)
]

API_URL = 'https://api.adsabs.harvard.edu/v1/search/query'
FIELDS = 'bibcode,identifier,title,author,year,pub,citation_count,property'

HERE = os.path.dirname(os.path.abspath(__file__))
REFS_FILE = os.path.join(HERE, '..', '..', 'ads_refs.tsv')

# Utility functions


def get_token():

    for var in ('ADS_API_TOKEN', 'ADS_DEV_KEY'):
        if os.environ.get(var):
            return os.environ[var].strip()

    path = os.path.expanduser('~/.ads/dev_key')
    if os.path.exists(path):
        with open(path) as f:
            return f.read().strip()

    sys.exit('No SciX/ADS API token found (set ADS_API_TOKEN)')


def query(token, q, **params):

    docs = []
    highlights = {}
    start = 0

    while True:

        r = requests.get(API_URL, headers={'Authorization': f'Bearer {token}'},
                         params={'q': q, 'rows': 200, 'start': start, **params})
        r.raise_for_status()
        data = r.json()

        docs += data['response']['docs']
        highlights.update(data.get('highlighting', {}))

        start += 200
        if start >= data['response']['numFound']:
            return docs, highlights


def read_bibcodes(filename):

    # Read a file of bibcodes, returning a dict of bibcode -> tags

    entries = {}

    with open(os.path.join(HERE, filename)) as f:
        for line in f:
            line = line.split('#')[0].split()
            if line:
                entries[line[0]] = set(line[1:])

    return entries


def fetch_metadata(token, bibcodes):

    # Fetch metadata, searching on identifier so that alternate
    # bibcodes (e.g., arXiv bibcodes superseded by journal bibcodes)
    # still resolve

    meta = {}

    for i in range(0, len(bibcodes), 50):

        chunk = bibcodes[i:i+50]
        q = 'identifier:(' + ' OR '.join(f'"{b}"' for b in chunk) + ')'

        docs, _ = query(token, q, fl=FIELDS)

        for doc in docs:
            ids = set(doc.get('identifier', [])) | {doc['bibcode']}
            for b in chunk:
                if b in ids:
                    meta[b] = doc

    missing = [b for b in bibcodes if b not in meta]
    if missing:
        sys.exit('Bibcodes not found: ' + ', '.join(missing))

    for b, doc in meta.items():
        if doc['bibcode'] != b:
            print(f'Note: {b} is now {doc["bibcode"]}; consider updating gyre-papers.txt')

    return meta


def fold(s):

    # Lower-case and strip diacritics

    s = unicodedata.normalize('NFKD', s)
    return ''.join(c for c in s if not unicodedata.combining(c)).lower()


def first_author_keys(metas):

    # Assign each paper a key identifying its first author. Names are
    # grouped by surname; within a surname, a given name that is a
    # prefix of another (e.g., 'R' and 'Rich' of 'Richard') is merged
    # into it, provided the merge is unambiguous

    names = {}

    for b, doc in metas.items():
        author = doc['author'][0] if doc.get('author') else 'Unknown'
        surname, _, given = author.partition(',')
        given = re.split(r'[\s.\-]+', fold(given).strip())[0] if given.strip() else ''
        names[b] = (fold(surname).strip(), given)

    keys = {}

    for b, (surname, given) in names.items():
        givens = {g for s, g in names.values() if s == surname and g}
        longer = {g for g in givens if g.startswith(given) and g != given} if given else set()
        if len(longer) == 1:
            # Merge into the longer name, unless that is itself ambiguous
            target = longer.pop()
            if len({g for g in givens if g.startswith(target)}) == 1:
                given = target
        keys[b] = (surname, given)

    return keys


def h_index(counts):

    counts = sorted(counts, reverse=True)
    return sum(1 for i, c in enumerate(counts) if c >= i+1)


def clean_title(doc):

    title = doc['title'][0] if doc.get('title') else '(untitled)'
    title = html.unescape(re.sub(r'<[^>]+>', '', title))
    title = re.sub(r'\s+', ' ', title).strip()

    return title


def rst_escape(s):

    return re.sub(r'([\\`*_|])', r'\\\1', s)


def short_authors(doc):

    authors = [a.split(',')[0].strip() for a in doc.get('author', ['Unknown'])]

    if len(authors) == 1:
        return authors[0]
    elif len(authors) == 2:
        return f'{authors[0]} & {authors[1]}'
    else:
        return f'{authors[0]} et al.'


def update_refs(metas):

    # Make sure every paper has a citation key in the documentation's
    # ads_refs.tsv (reusing existing keys where the bibcode is already
    # present), then regenerate ads_refs.dat. Returns a dict of
    # bibcode -> key

    with open(REFS_FILE, newline='') as f:
        eol = '\r\n' if '\r\n' in f.readline() else '\n'
        f.seek(0)
        reader = csv.reader(f, delimiter='\t')
        header = next(reader)
        refs = [tuple(row) for row in reader if row]

    by_bibcode = {bibcode: key for key, bibcode in refs}
    used = {key for key, _ in refs}

    # Group papers needing new keys by key base (surname:year)

    groups = {}

    for b, doc in sorted(metas.items(), key=lambda x: x[1]['bibcode']):

        bibcode = doc['bibcode']
        if bibcode in by_bibcode:
            continue

        surname = doc['author'][0].split(',')[0] if doc.get('author') else 'anon'
        base = re.sub(r'[^a-z-]', '', fold(surname).replace(' ', '-')) + ':' + doc['year']

        groups.setdefault(base, []).append(bibcode)

    # Assign keys, adding letter suffixes when the base is ambiguous

    new = []

    for base, bibcodes in groups.items():

        clash = len(bibcodes) > 1 or any(k.rstrip('abcdefghijklmnopqrstuvwxyz') == base
                                         for k in used)

        suffixes = iter('abcdefghijklmnopqrstuvwxyz')

        for bibcode in bibcodes:
            key = base
            if clash:
                key = base + next(s for s in suffixes if base+s not in used)
            used.add(key)
            by_bibcode[bibcode] = key
            new.append((key, bibcode))

    if new:

        refs = sorted(refs + new)

        with open(REFS_FILE, 'w', newline='') as f:
            writer = csv.writer(f, delimiter='\t', lineterminator=eol)
            writer.writerow(header)
            writer.writerows(refs)

        print(f'Added {len(new)} keys to {os.path.basename(REFS_FILE)}')

    # Regenerate ads_refs.dat (only new or changed entries are queried)

    subprocess.run([sys.executable, 'build_ads_data.py'], cwd=os.path.dirname(REFS_FILE),
                   check=True)

    return {b: by_bibcode[doc['bibcode']] for b, doc in metas.items()}


def cite_entry(doc, key):

    return f':ads_citet:`{key}`'


def word_list(docs):

    # Return a spelling:word-list directive containing every word in
    # the titles of docs, so that paper titles are not spell-checked
    # (the spelling:ignore role doesn't survive the smartquotes
    # transform)

    words = set()
    for doc in docs:
        words |= set(re.findall(r'[^\W\d_]+', clean_title(doc)))

    return '.. spelling:word-list::\n\n' + ''.join(f'   {w}\n' for w in sorted(words)) + '\n'


# Build mode


def build(token):

    entries = read_bibcodes('gyre-papers.txt')
    metas = fetch_metadata(token, list(entries))

    keys = first_author_keys(metas)
    cite_keys = update_refs(metas)

    # Papers whose citations count towards the citation statistics
    # (those tagged 'nocites', e.g. MESA instrument papers, are
    # excluded since their citations mostly reflect other software)

    cited = [b for b in metas if 'nocites' not in entries[b]]
    nocites = sorted((b for b in metas if 'nocites' in entries[b]),
                     key=lambda b: metas[b]['bibcode'])

    years = sorted({int(doc['year']) for doc in metas.values()})
    this_year = datetime.date.today().year

    # Per-year statistics

    rows = []
    seen = set()
    cum_papers = 0

    for year in range(years[0], years[-1]+1):

        bs = sorted(b for b, doc in metas.items() if int(doc['year']) == year)

        new = {keys[b] for b in bs} - seen
        n_new_papers = sum(1 for b in bs if keys[b] in new)
        seen |= new
        cum_papers += len(bs)

        rows.append({
            'year': year,
            'papers': len(bs),
            'tides': sum(1 for b in bs if 'tides' in entries[b]),
            'new_authors': len(new),
            'new_author_papers': n_new_papers,
            'cum_papers': cum_papers,
            'cum_authors': len(seen),
            'citations': sum(metas[b].get('citation_count', 0) for b in bs if b in cited),
        })

    # Overall statistics

    counts = [metas[b].get('citation_count', 0) for b in cited]

    n_papers = len(metas)
    n_refereed = sum(1 for doc in metas.values() if 'REFEREED' in doc.get('property', []))
    n_tides = sum(1 for e in entries.values() if 'tides' in e)
    n_authors = len(set(keys.values()))

    recent = [r for r in rows if this_year-5 <= r['year'] < this_year]

    with open(os.path.join(HERE, 'stats.inc'), 'w') as f:

        f.write(f'''.. This file is generated by build_gyre_papers.py; do not edit

.. list-table::
   :widths: 70 30

   * - Papers using GYRE
     - {n_papers}
   * - ... of which refereed
     - {n_refereed}
   * - ... of which use GYRE-tides
     - {n_tides}
   * - Distinct first authors
     - {n_authors}
   * - Papers per year (average over {recent[0]['year']}--{recent[-1]['year']})
     - {sum(r['papers'] for r in recent)/len(recent):.0f}
   * - Total citations to these papers
     - {sum(counts)}
   * - Median citations per paper
     - {statistics.median(counts):.0f}
   * - :wiki:`h-index <H-index>` of these papers
     - {h_index(counts)}

Statistics compiled on {datetime.date.today().isoformat()} from
`SciX <https://scixplorer.org/>`__ data.
''')

        if nocites:
            refs = [f':ads_citet:`{cite_keys[b]}`' for b in nocites]
            refs = refs[0] if len(refs) == 1 else ', '.join(refs[:-1]) + ' and ' + refs[-1]
            n_excl = sum(metas[b].get('citation_count', 0) for b in nocites)
            f.write(f'''
.. note::

   The citation statistics on this page (including the per-year
   citations and the most-cited list below) exclude {refs}. These
   MESA instrument papers use GYRE, but their {n_excl} citations
   mostly reflect use of MESA rather than GYRE.
''')

    with open(os.path.join(HERE, 'years.inc'), 'w') as f:

        f.write('''.. This file is generated by build_gyre_papers.py; do not edit

.. list-table::
   :header-rows: 1
   :widths: 10 10 22 18 20 20
   :align: center

   * - Year
     - Papers
     - Using GYRE-tides
     - New first authors
     - Cumulative first authors
     - Citations to papers
''')

        for r in reversed(rows):
            note = '\\ [#partial]_' if r['year'] == this_year else ''
            f.write(f'''   * - {r['year']}{note}
     - {r['papers']}
     - {r['tides']}
     - {r['new_authors']}
     - {r['cum_authors']}
     - {r['citations']}
''')

        if rows[-1]['year'] == this_year:
            f.write('\n.. [#partial] Partial year, up to the compilation date given above.\n')

    with open(os.path.join(HERE, 'top-cited.inc'), 'w') as f:

        f.write('.. This file is generated by build_gyre_papers.py; do not edit\n\n')

        top = sorted(cited, key=lambda b: -metas[b].get('citation_count', 0))[:10]

        f.write(word_list(metas[b] for b in top))

        for b in top:
            doc = metas[b]
            f.write(f'#. {cite_entry(doc, cite_keys[b])}: '
                    f'{rst_escape(clean_title(doc))} '
                    f'({doc.get("citation_count", 0)} citations)\n')

    with open(os.path.join(HERE, 'papers.inc'), 'w') as f:

        f.write('.. This file is generated by build_gyre_papers.py; do not edit\n\n')

        f.write(word_list(metas.values()))

        for year in reversed(years):

            bs = sorted((b for b, doc in metas.items() if int(doc['year']) == year),
                        key=lambda b: (fold(metas[b]['author'][0]), b))

            f.write(f'\n.. rubric:: {year}\n\n')

            for b in bs:
                doc = metas[b]
                tag = ' [GYRE-tides]' if 'tides' in entries[b] else ''
                f.write(f'* {cite_entry(doc, cite_keys[b])}: '
                        f'{rst_escape(clean_title(doc))}{tag}\n')

    plot(rows, this_year)

    print(f'Wrote page data for {n_papers} papers')


def plot(rows, this_year):

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    sys.path.insert(0, os.path.join(HERE, '..', '..', 'python'))
    from colors import BLUE, ORANGE

    plt.style.use(os.path.join(HERE, 'web.mplstyle'))

    year = [r['year'] for r in rows]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 7), sharex=True)

    # Papers per year, split by whether the first author is new

    returning = [r['papers'] - r['new_author_papers'] for r in rows]
    new = [r['new_author_papers'] for r in rows]

    ax1.bar(year, returning, width=0.8, color=BLUE, edgecolor='white', linewidth=1,
            label='returning first author')
    ax1.bar(year, new, bottom=returning, width=0.8, color=ORANGE, edgecolor='white',
            linewidth=1, label='new first author')

    if year[-1] == this_year:
        ax1.annotate('partial\nyear', (this_year, rows[-1]['papers']), xytext=(0, 4),
                     textcoords='offset points', ha='center', va='bottom', fontsize=11)

    ax1.set_ylim(0, 1.15*max(r['papers'] for r in rows))
    ax1.set_ylabel('Papers per year')
    ax1.legend(loc='upper left')
    ax1.xaxis.set_tick_params(which='minor', bottom=False, top=False)

    # Cumulative papers and first authors

    ax2.plot(year, [r['cum_papers'] for r in rows], color=BLUE, marker='o',
             markersize=6, label='papers')
    ax2.plot(year, [r['cum_authors'] for r in rows], color=ORANGE, marker='o',
             markersize=6, label='distinct first authors')

    ax2.set_xlabel('Year')
    ax2.set_ylabel('Cumulative total')
    ax2.legend(loc='upper left')
    ax2.set_xticks(year[::2])
    ax2.xaxis.set_tick_params(which='minor', bottom=False, top=False)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'fig_gyre_papers.svg'))


# Candidates mode


def candidates(token):

    known = set(read_bibcodes('gyre-papers.txt')) | set(read_bibcodes('excluded.txt'))

    q = 'citations(bibcode:(' + ' OR '.join(FOUNDATION_BIBCODES) + '))'
    docs, hl = query(token, q, fl='id,' + FIELDS, sort='date desc', hl='true',
                     **{'hl.q': 'GYRE OR gyre_tides OR "gyre-tides"',
                        'hl.fl': 'body,ack,abstract', 'hl.snippets': 4,
                        'hl.fragsize': 300})

    new = [doc for doc in docs
           if not (known & (set(doc.get('identifier', [])) | {doc['bibcode']}))]

    for doc in new:
        print(f'\n{doc["bibcode"]}  {short_authors(doc)} ({doc["year"]})')
        print(f'  {clean_title(doc)}')
        # SciX full-text coverage and highlighting are incomplete, so
        # an absence of snippets doesn't mean GYRE isn't used
        if not any(hl.get(doc['id'], {}).values()):
            print('  [no GYRE snippets found in SciX; check the paper (e.g., on arXiv) directly]')
        for field, snips in hl.get(doc['id'], {}).items():
            for s in snips:
                s = re.sub(r'\s+', ' ', html.unescape(s)).replace('<em>', '**').replace('</em>', '**')
                print(f'  {field}: ...{s}...')

    print(f'\n{len(new)} unclassified citing papers; add each to gyre-papers.txt or excluded.txt')


# Main


if __name__ == '__main__':

    parser = argparse.ArgumentParser(description='Build the Papers Using GYRE page')
    parser.add_argument('--candidates', action='store_true',
                        help='list citing papers not yet classified')
    args = parser.parse_args()

    token = get_token()

    if args.candidates:
        candidates(token)
    else:
        build(token)
