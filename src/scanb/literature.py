"""Verify bibliography candidates against primary metadata and opened records."""

from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import html
from html.parser import HTMLParser
import json
import re
from urllib.parse import quote

import requests

from .tables import tex_escape


TIMEOUT = (10, 25)
AGENT = 'SCAN-B repeatability study reference verification'


def _clean(value):
    return ' '.join(html.unescape(re.sub(r'<[^>]+>', ' ', value or '')).split())


class _Metadata(HTMLParser):
    def __init__(self):
        super().__init__()
        self.data = {}

    def handle_starttag(self, tag, attrs):
        cells = dict(attrs)
        name = cells.get('name', '').lower()
        if tag == 'meta' and name and cells.get('content'):
            self.data.setdefault(name, []).append(cells['content'])


def _get(url, **params):
    response = requests.get(url, headers={'User-Agent': AGENT}, timeout=TIMEOUT, **params)
    response.raise_for_status()
    return response


def _opened_metadata(url):
    response = _get(url)
    parser = _Metadata()
    parser.feed(response.text)
    return response.url, parser.data


def _europe(query):
    response = _get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',
                    params={'query': query, 'format': 'json', 'resultType': 'core', 'pageSize': 5})
    return response.url, response.json()['resultList']['result']


def _authors(values):
    return [', '.join(part for part in (entry.get('family'), entry.get('given')) if part)
            or entry.get('name', '') for entry in values]


def _crossref(doi):
    url = 'https://api.crossref.org/works/' + quote(doi, safe='')
    response = _get(url)
    return response.url, response.json()['message']


def _resolve(candidate):
    ident, kind = candidate['identifier'], candidate['kind']
    if not ident or kind == 'lead':
        raise ValueError('No stable identifier furnished')
    if kind == 'arxiv':
        source, attributes = _opened_metadata('https://arxiv.org/abs/' + ident)
        title = attributes['citation_title'][0]
        authors = attributes.get('citation_author', [])
        year = attributes['citation_date'][0][:4]
        abstract = (attributes.get('dc.description') or attributes.get('description') or [''])[0]
        return dict(title=title, authors=authors, year=year, journal='arXiv', doi='', source=source,
                    opened=source, abstract=abstract, identity=ident)
    if kind == 'dataset':
        response = _get('https://api.datacite.org/dois/' + quote(ident, safe=''))
        record = response.json()['data']['attributes']
        opened, values = _opened_metadata(record['url'])
        descriptions = record.get('descriptions') or []
        abstract = descriptions[0]['description'] if descriptions else ' '.join(values.get('description', []))
        return dict(title=record['titles'][0]['title'], authors=[row['name'] for row in record['creators']],
                    year=record['publicationYear'], journal=record['publisher'], doi=ident,
                    source=response.url, opened=opened, abstract=abstract, identity=record['doi'])
    if kind == 'pmid':
        source, matches = _europe(f'EXT_ID:{ident} AND SRC:MED')
        record = next(match for match in matches if match.get('pmid') == ident)
        doi = record.get('doi', '')
        if not doi:
            return dict(title=record['title'], authors=record['authorString'].split(', '), year=record['pubYear'],
                        journal=record['journalTitle'], doi='', source=source, opened=source,
                        abstract=record.get('abstractText', ''), identity=ident)
    else:
        doi = ident
    source, record = _crossref(doi)
    if record['DOI'].casefold() != doi.casefold():
        raise ValueError('DOI did not resolve to the requested identifier')
    title = record['title'][0]
    abstract = record.get('abstract', '')
    opened = source if abstract else ''
    if not opened:
        try:
            url, matches = _europe(f'DOI:"{doi}"')
            record_at_id = next((item for item in matches if item.get('doi', '').casefold() == doi.casefold()), None)
            if record_at_id and record_at_id.get('abstractText'):
                opened, abstract = url, record_at_id['abstractText']
        except requests.RequestException:
            pass
    if not opened:
        try:
            url, attributes = _opened_metadata('https://doi.org/' + doi)
            description = (attributes.get('citation_abstract') or attributes.get('dc.description') or
                           attributes.get('description') or [''])[0]
            publisher_titles = [*attributes.get('citation_title', []), *attributes.get('dc.title', [])]
            if publisher_titles and any(_clean(value).casefold() == _clean(title).casefold() for value in publisher_titles):
                opened, abstract = url, description or 'Publisher article record with matching title'
        except requests.RequestException:
            pass
    return dict(title=title, authors=_authors(record.get('author', [])),
                year=record['issued']['date-parts'][0][0], journal=(record.get('container-title') or [''])[0],
                doi=doi, source=source, opened=opened, abstract=abstract, identity=record['DOI'])


def _candidate(row):
    try:
        found = _resolve(row)
        if row['title_check'].casefold() not in _clean(found['title']).casefold():
            raise ValueError(f"Title check failed for {_clean(found['title'])}")
        abstract = _clean(found['abstract'])
        authors = [name for name in found['authors'] if name]
        if not found['opened'] or not abstract or not authors or not found['year']:
            raise ValueError('Primary article or abstract evidence or publication metadata unavailable')
        return dict(key=row['key'], identifier=found['identity'], type=row['kind'], title=_clean(found['title']),
                    authors=' and '.join(authors), year=found['year'], journal=_clean(found['journal']),
                    doi=found['doi'], metadata_url=found['source'], opened_url=found['opened'],
                    record_sha256=sha256(abstract.encode()).hexdigest()), None
    except (requests.RequestException, ValueError, KeyError, TypeError, StopIteration, IndexError) as error:
        return None, dict(key=row['key'], identifier=row['identifier'], reason=str(error))


def _bibliography(records):
    lines = []
    for row in records:
        form = 'article' if row['type'] in ('doi', 'pmid') else 'misc'
        canonical_url = 'https://doi.org/' + row['doi'] if row['doi'] else row['opened_url']
        values = {'author': row['authors'], 'title': '{' + tex_escape(row['title']) + '}',
                  'year': str(row['year']), 'url': canonical_url}
        if row['journal']:
            values['journal' if form == 'article' else 'howpublished'] = tex_escape(row['journal'])
        if row['doi']:
            values['doi'] = row['doi']
        rendered = ',\n'.join(f'  {key} = {{{value}}}' for key, value in values.items())
        lines.append(f'@{form}{{{row["key"]},\n{rendered}\n}}')
    return '\n\n'.join(lines) + '\n'


def _write_csv(path, records, fields):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)


def verify_literature(root):
    literature = root / 'literature'
    with (literature / 'leads.csv').open(encoding='utf-8', newline='') as stream:
        leads = list(csv.DictReader(stream))
    with ThreadPoolExecutor(max_workers=5) as pool:
        observed = list(pool.map(_candidate, leads))
    verified = [row for row, problem in observed if row is not None]
    rejected = [problem for row, problem in observed if problem is not None]
    manual_path = literature / 'manual_verifications.csv'
    if manual_path.is_file():
        found = {row['key'] for row in verified}
        with manual_path.open(encoding='utf-8', newline='') as stream:
            for row in csv.DictReader(stream):
                evidence = row.pop('evidence')
                if row['key'] not in found:
                    row['record_sha256'] = sha256(evidence.encode()).hexdigest()
                    verified.append(row)
                    found.add(row['key'])
        rejected = [row for row in rejected if row['key'] not in found]
    fields = ('key', 'identifier', 'type', 'title', 'authors', 'year', 'journal', 'doi',
              'metadata_url', 'opened_url', 'record_sha256')
    _write_csv(literature / 'verified.csv', verified, fields)
    _write_csv(literature / 'unverified.csv', rejected, ('key', 'identifier', 'reason'))
    (root / 'manuscript/references.bib').write_text(_bibliography(verified), encoding='utf-8')
    print(json.dumps({'verified': len(verified), 'unverified': len(rejected)}), flush=True)
    if not 40 <= len(verified) <= 60:
        raise SystemExit('P10 requires 40 to 60 verified references. Review literature/unverified.csv.')
    return verified
