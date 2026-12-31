"""Readable one-column HTML for Quick Look and other restricted viewers."""
from pathlib import Path
from base64 import b64encode
from bs4 import BeautifulSoup
import json, re, zipfile

def soup(x):
    return BeautifulSoup(x, 'html.parser')

def mobile_logo(src):
    # The supplied 180px package icon is already sized for the logo here.
    if src.is_dir(): raw=(src/'apple-touch-icon.png').read_bytes()
    else:
        with zipfile.ZipFile(src) as z:
            prefix = 'docs/' if 'docs/index.html' in z.namelist() else ''
            raw=z.read(prefix+'apple-touch-icon.png')
    return 'data:image/png;base64,'+b64encode(raw).decode('ascii')

def results_table(pages):
    # The tutorial may use different trial sizes from the homepage.
    table=soup(pages['biometrics.html']).select_one('main table')
    if table is None:
        raise ValueError('Rebuild the homepage comparison before creating the preview.')
    return table

def reading_view(pages, assets):
    # Keep every ordinary documentation page directly in the top-level file,
    # with native fragment links even when all JavaScript and frames are stripped.
    first=['index.html','articles/index.html','articles/borrowing.html',
           'articles/assignment.html','articles/tuning.html','articles/evaluation.html',
           'articles/related.html','articles/single-trial.html',
           'reference/index.html']
    names=list(dict.fromkeys(first + list(pages)))
    roots={}
    for name in names:
        if name in ('404.html','articles/methods.html'): continue
        article=soup(pages[name]).select_one('main#main')
        if article: roots[name]=article
    home=roots['index.html']
    # Standard HTML text and links come before any large media or JS.
    home.select_one('h1').append(soup('<small>0.1.0 · Documentation preview</small>').small)
    home.select_one('.guide-links').replace_with(soup(
        '<nav class="quick"><a href="#/articles/borrowing.html">Start the tutorial</a>'
        '<a href="#/articles/index.html">Tutorials</a><a href="#/reference/index.html">Functions</a>'
        '<a href="#/articles/related.html">Secondary outcomes and different covariates</a></nav>').nav)
    header=home.select_one('.page-header')
    header.insert_after(soup('<p class="notice">For interactive charts and search, save this HTML file and open it in a web browser.</p>').p)
    home.select_one('iframe.paper-demo').replace_with(results_table(pages))
    sections=[]
    for name,doc in roots.items():
        if name=='articles/tuning.html':
            # The static reading view strips form controls.
            for node in doc.find_all(string=re.compile('Use the checkboxes to show')):
                node.replace_with(re.sub(r'Use the checkboxes to show or hide individual curves\.', '', node))
        doc.name='article'
        doc.attrs={'id':'/'+name}
        for t in doc.select('.anchor, .logo, .d-none, .visually-hidden, script, style, template, iframe, button, input, form, colgroup'):
            t.decompose()
        for t in doc.select('[id]'): t['id']='/'+name+'#'+t['id']
        for t in doc.select('[style]'): del t['style']
        for t in doc.select('a[href]'):
            link=t['href']
            if link in ('#',''): t.unwrap();continue
            if link.startswith('#/'):
                linked=link[2:].split('#')[0]
                if linked not in roots:
                    # Supplemental interactive charts are JS only.
                    t.unwrap();continue
                t.attrs={'href':link}
            elif link.startswith('#'):
                t.attrs={'href':'#/'+name+link}
            else:
                t.attrs={'href':link,'rel':'noreferrer noopener','target':'_blank'}
        for t in doc.select('img'):
            t.attrs={'src':t['src'],'alt':t.get('alt','')}
        for t in doc.select('table'):
            t.wrap(soup('<div class="table-scroll"></div>').div)
        if name!='index.html':
            doc.insert(0,soup('<nav class="jump"><a href="#/index.html">IntegrativeITR</a> · <a href="#/articles/index.html">Tutorials</a> · <a href="#/reference/index.html">Functions</a></nav>').nav)
        sections.append(str(doc))
    html='<main id="note">'+'\n'.join(sections)+'</main>'
    # Require all links to work without JS, including article and reference links.
    tree=soup(html)
    ids={e['id'] for e in tree.select('[id]')}
    bad={a['href'] for a in tree.select('a[href^="#"]') if a['href'][1:] not in ids}
    if bad: raise ValueError('Missing document anchors: '+str(bad)[:300])
    assert not tree.select('script,iframe,aside,form,button')
    return re.sub(r'@@ASSET\[([^\]]+)\]@@', lambda m:assets[m[1]], html)
