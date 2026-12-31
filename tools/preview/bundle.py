"""Read the built documentation and resolve its relative links locally."""
from pathlib import Path
from base64 import b64encode
from urllib.parse import unquote, urlsplit
from html import escape, unescape
import re, zipfile, json, mimetypes, posixpath

def site_bundle(src):
    if src.is_dir():
        files = {p.relative_to(src).as_posix(): p.read_bytes() for p in src.rglob('*')
                 if p.is_file() and not p.is_symlink() and not p.name.startswith('.')}
    else:
        with zipfile.ZipFile(src) as z:
            prefix = 'docs/' if 'docs/index.html' in z.namelist() else ''
            files = {p[len(prefix):]: z.read(p) for p in z.namelist() if p.startswith(prefix) and not p.endswith('/')}
    def text(p):
        return files[p].decode('utf-8')
    def resolve(page, target):
        path = posixpath.normpath(posixpath.join(posixpath.dirname(page), unquote(target))).lstrip('/')
        if path not in files and path.rstrip('/')+'/index.html' in files:
            path = path.rstrip('/')+'/index.html'
        if path not in files:
            raise ValueError('Missing local link in '+page+' to '+target)
        return path
    def as_data(name, payload=None):
        types = {'.js':'text/javascript', '.R':'text/plain', '.csv':'text/csv',
                 '.woff2':'font/woff2','.ttf':'font/ttf','.gz':'application/gzip'}
        mime = types.get(Path(name).suffix, mimetypes.guess_type(name)[0] or 'application/octet-stream')
        return 'data:'+mime+';base64,'+b64encode(files[name] if payload is None else payload).decode('ascii')

    # Retain the pkgdown search UI and point it to the JSON bundled in this page.
    script = text('pkgdown.js')
    for old, revised in [
        ('var toMark = url.searchParams.get("q");', 'var toMark = parent.searchTerm;'),
        ('var response = await fetch($("#search-input").data("search-index"));', ''),
        ('var data = await response.json();', 'var data = parent.siteSearch;'),
        ('window.location.href = s.path + "?q=" + q + "#" + s.id;',
         'if (typeof s.path === "string" && s.path.startsWith("/")) parent.lookup(s.path, q, s.id);')]:
        if old not in script:
            raise ValueError('Review new pkgdown search code')
        script = script.replace(old, revised)
    files['pkgdown.js'] = script.encode()
    assets = {}
    links = {}
    def asset(path):
        if path not in assets:
            if path.endswith('.css'):
                def cssurl(m):
                    u = m.group(1).strip(' \'"')
                    if u.startswith(('data:', '#')): return m.group(0)
                    if urlsplit(u).scheme: raise ValueError('External stylesheet dependency: '+u)
                    f = resolve(path, urlsplit(u).path)
                    return 'url("'+as_data(f)+'")'
                # Current desktop and mobile browsers all understand WOFF2. Avoid
                # embedding the same legacy TrueType fallback for each alias.
                raw_css = re.sub(r'(format\("woff2"\)),\s*url\("[^"]+\.ttf"\)\s*format\("truetype"\)',
                                 r'\1', text(path))
                css = re.sub(r'url\(([^)]+)\)',cssurl,raw_css)
                assets[path] = as_data(path, css.encode())
            else:
                assets[path] = as_data(path)
        return '@@ASSET[' + path + ']@@'
    def pack(page):
        html = text(page)
        if page == '404.html':
            # pkgdown writes absolute URLs here because requests can originate
            # in any directory. Route old bookmarks within the offline copy.
            site = re.search(r'<script src="(https?://[^"]+/)pkgdown\.js"', html)
            if site:
                html = html.replace(site[1] + '#main', '#main').replace(site[1], '')
        html = re.sub(r'<link\s+rel="(?:icon|apple-touch-icon|manifest|canonical)"[^>]*>', '', html, flags=re.I)
        # No file:// redirects into a folder the reader may not have.
        html = re.sub(r'<meta http-equiv="refresh"[^>]+>', '', html, flags=re.I)
        def rewrite(m):
            tag = m.group(1)
            name = m.group(2).lower()
            field = m.group(3)
            raw = unescape(m.group(4))
            u = urlsplit(raw)
            if u.scheme or u.netloc:
                if name == 'a' and u.scheme in ('https','http'):
                    return m.group(0)+' target="_blank" rel="noopener noreferrer"'
                if u.scheme not in ('data:', 'mailto:'): raise ValueError('External dependency: '+raw)
                return m.group(0)
            if not u.path: return m.group(0)
            path = resolve(page, u.path)
            if name == 'iframe':
                return tag+'srcdoc="'+escape(pack(path), quote=True)+'"'
            if name == 'a':
                if path.endswith('.html'):
                    links.setdefault(page, []).append((path, u.fragment))
                    return tag+'href="#/'+path+('#'+escape(u.fragment,quote=True) if u.fragment else '')+'" target="_top"'
                return tag+'download="'+escape(posixpath.basename(path),quote=True)+'" href="'+asset(path)+'"'
            return tag+field+'="'+asset(path)+'"'
        return re.sub(r'(<(a|script|img|link|iframe|source)\b[^>]*?\s)(src|href)="([^"]*)"', rewrite, html, flags=re.I)

    pages = {p: pack(p) for p in sorted(files) if p.endswith('.html')}
    for page, dests in links.items():
        for target, frag in dests:
            if target not in pages: raise ValueError('Missing '+target)
            if frag and ('id="'+unquote(frag)+'"') not in pages[target]: raise ValueError('Missing anchor '+target+'#'+frag)
    search = [row for row in json.loads(text('search.json')) if row.get('path')]
    assert all(r['path'].lstrip('/') in pages for r in search)
    return dict(assets=assets, pages=pages, search=search)
