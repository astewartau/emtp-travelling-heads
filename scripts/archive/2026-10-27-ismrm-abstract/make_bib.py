"""Fetch Crossref metadata and print a Vancouver-style bibliography."""
import json, urllib.request, html, re
DOIS = ['10.1002/mrm.30006', '10.1038/nn.4393', '10.1038/s41593-022-01074-w', '10.1002/nbm.3491', '10.1002/mrm.27410',
        '10.1016/j.neuroimage.2020.117358', '10.1371/journal.pbio.3000042', '10.1016/j.neuroimage.2017.11.024',
        '10.1002/mrm.29048', '10.1002/hbm.24750', '10.1016/j.media.2023.102789',
        '10.1002/mrm.28563', '10.1364/OL.28.001194', '10.1002/nbm.1670', '10.1002/mrm.27483']
def get(d):
    with urllib.request.urlopen(f'https://api.crossref.org/works/{d}', timeout=30) as r:
        return json.load(r)['message']
out = []
for d in DOIS:
    m = get(d)
    au = m.get('author', [])
    names = []
    for a in au:
        if 'family' in a:
            ini = ''.join(p[0] for p in re.split(r'[\s.-]+', a.get('given', '')) if p)
            names.append(f"{a['family']} {ini}".strip())
        elif 'name' in a: names.append(a['name'])
    auth = ', '.join(names[:6]) + (', et al.' if len(names) > 6 else '.')
    title = re.sub('<[^>]+>', '', html.unescape(m['title'][0])).rstrip('.')
    j = (m.get('short-container-title') or m.get('container-title') or [''])[0]
    pub = m.get('published-print') or m.get('published-online') or m.get('issued')
    y = pub['date-parts'][0][0]
    vol, iss, pg = m.get('volume', ''), m.get('issue', ''), m.get('page', '') or m.get('article-number', '')
    s = f"{auth} {title}. {j}. {y}"
    if vol: s += f";{vol}"
    if iss: s += f"({iss})"
    if pg: s += f":{pg}"
    s += f". doi:{d}"
    out.append(s)
print('\n'.join(out))
