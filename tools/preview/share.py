"""Build one portable HTML preview from a local pkgdown site."""
from pathlib import Path
from bs4 import BeautifulSoup
from bundle import site_bundle
from plain import reading_view, mobile_logo, results_table
import json, re, sys

here = Path(__file__).resolve().parent
preview = "--pre-release" in sys.argv[1:]
args = [a for a in sys.argv[1:] if a != "--pre-release"]
src = Path(args[0]) if args else here.parents[1] / "docs"
out = Path(args[1]) if len(args) > 1 else here.parents[2] / "IntegrativeITR-preview.html"
if src.is_dir() and src.resolve() in out.resolve().parents:
    raise ValueError("Choose a destination outside the site directory.")
data = site_bundle(src)
pages=data['pages']
license_text = pages.get('LICENSE-text.html', '')
assert 'GNU GENERAL PUBLIC LICENSE' in license_text and 'Version 3, 29 June 2007' in license_text
exclude = {'articles/weighting.html', 'RELATED.html', 'REFERENCES.html', 'DEVELOPMENT.html'}
for remove in exclude: pages.pop(remove,None)
def parse(s):
    return BeautifulSoup(s, 'html.parser')
def edit_page(name, source):
    if 'navbar-brand' not in source: return source
    page=parse(source)
    if preview:
        for link in page.select('a[href^="https://github.com/krisyuanbian/IntegrativeITR"]'):
            if link.find_parent('nav'):
                link.decompose()
            else:
                link.unwrap()
        if name == 'index.html':
            page.find(id='installation').find_next_sibling('p').string = (
                'After the public release, use R 4.1 or later to install IntegrativeITR from GitHub.')
    # Only clipboard buttons use this 1.7 MB symbol font. Give them a text label.
    for el in page.select('link[href*="font-awesome"]'): el.decompose()
    for link in page.select('a[href]'):
        href=link['href']
        if href.startswith('#/DEVELOPMENT.html'):
            if link.previous_sibling and str(link.previous_sibling).strip()=='·': link.previous_sibling.extract()
            link.decompose()
        elif link.has_attr('download'):
            if name=='index.html' and link.get('download','').endswith('.tar.gz'):
                continue
            link.unwrap()
    if name=='index.html':
        install=page.find(id='installation')
        if install and page.select_one('a[download$=".tar.gz"]'):
            container = install.find_parent('div', class_='section')
            for part in list(container.find_all(recursive=False)):
                if part is not install: part.decompose()
            container.append(parse('<p>Open R 4.1 or later and run the commands below. Select the IntegrativeITR source archive supplied separately.</p>').p)
            container.append(parse('<pre><code>if (!requireNamespace("digest", quietly = TRUE)) install.packages("digest")\ninstall.packages(file.choose(), repos = NULL, type = "source")</code></pre>').pre)
    if page.title:
        page.title.string=page.title.get_text()+' · Documentation preview'
    label=page.select_one('nav .nav-text')
    if label:
        label.clear()
        label.append('0.1.0')
        label.append(parse('<span class="preview-tag">Documentation preview</span>').span)
        style=page.new_tag('style')
        style.string=""".btn-copy-ex .fa-copy::before{content:"Copy";font:500 .75rem system-ui,sans-serif}\n.preview-tag{display:inline-block;margin-left:.7rem;padding:.18rem .5rem;border-radius:.28rem;background:#e1efec;color:#065356;font:550 .77rem/1.4 system-ui,sans-serif}
@media(max-width:1199px){.preview-tag{display:block;margin:2px 0 0;padding:0;background:none;font-size:.7rem}}
@media(max-width:399px){.navbar-brand{font-size:1rem}.navbar .nav-text{max-width:99px;line-height:1.1}.preview-tag{font-size:.64rem;line-height:1.1}}"""
        page.head.append(style)
    for elem in page.select('meta[property="og:image"]'): elem.decompose()
    # Avoid instructions to open unavailable development files.
    for block in list(page.select('main p')):
        t=' '.join(block.stripped_strings)
        if 'source repository includes' in t:
            for phrase in block.find_all(string=lambda s: s and 'repository includes' in s):
                phrase.replace_with(re.sub(r'The\s+source\s+repository includes[^.]*\.', '', phrase))
    if name=='VALIDATION.html':
        for p in page.select('main p'):
            if 'Biometrics replication' in p.get_text() and 'Related methods' in p.get_text():
                p.clear()
                p.append(parse('<span><a href="#/articles/related.html" target="_top">Related methods</a> · <a href="#/OPTIMIZATION.html" target="_top">Optimization</a></span>').span)
    return str(page)
for name in list(pages): pages[name]=edit_page(name,pages[name])
# Strip executable downloads and other standalone files, retaining exactly
# what is referenced by a page for inline rendering.
used = set(re.findall(r'@@ASSET\[([^\]]+)\]@@', '\n'.join(pages.values())))
data['assets']={k:data['assets'][k] for k in sorted(used)}
if 'logo.png' in data['assets']: data['assets']['logo.png']=mobile_logo(src)
for p in used:
    assert p.lower().endswith(('.js','.css','.png','.svg','.jpg','.jpeg','.webp','.gif')),p
# Use the original headings and anchor ids, indexing the revised visible text.
search=[]
seen={}
for row in data['search']:
    name=row['path'].lstrip('/')
    if name not in pages: continue
    if name not in seen: seen[name]=parse(pages[name])
    page=seen[name]
    main=page.find('main')
    if not main: continue
    anchor=main.find(id=row.get('id')) if row.get('id') else main
    if not anchor: continue
    section=anchor.find_parent('div',class_='section') or anchor.find_parent('section') or main
    raw=' '.join(section.get_text(' ',strip=True).split())
    row['text']=raw[:18000]
    row['code']=''
    search.append(row)
data['search']=search
# The first part of the file is readable and navigable as ordinary HTML. The
# enhancement and its optional resources come after all explanatory text.
static=reading_view(pages,data['assets'])
shell=(here/'interactive.html').read_text().replace('@@READING_STYLE@@',(here/'reading.css').read_text()).replace('@@READING_DOCUMENT@@',static)
# If a viewer can render the outer site but not its demo, use a static table.
front=parse(pages['index.html'])
snapshot=parse('<div class="static-results"></div>').div
snapshot.append(results_table(pages))
front.select_one('iframe.paper-demo').insert_after(snapshot)
pages['index.html']=str(front)
safe=json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('<',r'\u003c').replace('\u2028',r'\u2028').replace('\u2029',r'\u2029')
output=shell.replace('@@PAYLOAD@@',safe)
for token in ('IntegrativeITR' + '-private','/Users/','/private/tmp/','127.0.0.1:8050','localhost:', '.tar.gz','DEVELOPMENT.html','Private development copy','No permission for public redistribution','download="','data:application/gzip','Build a private checkout'):
    if token in output: raise ValueError('Unexpected reference '+token)
for name,source in pages.items():
    for key in re.findall(r'href="#/([^"#?]+)',source):
        assert key in pages, (name,key)
out.write_text(output,encoding='utf8')
print(out.name,out.stat().st_size,'bytes,',len(pages),'pages,',len(used),'assets,',len(search),'search entries')
