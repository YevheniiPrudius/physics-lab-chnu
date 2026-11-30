# -*- coding: utf-8 -*-
"""Збирає js/glossary.js з tools/glossary/gloss_data.py.

Запуск з кореня проєкту:   python3 tools/glossary/build_glossary.py
Список «У моделях» для кожного терміна рахується заново з тексту документації
всіх моделей (models/*.html) за тими самими шаблонами пошуку, що й підказки.
Номери й назви моделей беруться з карток головної сторінки (index.html).
"""
import glob, html, json, os, re, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.dirname(__file__))
from gloss_data import E, CATS

idx = open(os.path.join(ROOT, 'index.html'), encoding='utf-8').read()
cards = re.findall(r'<a class="card[^"]*"[^>]*href="(models/[^"]+)"[^>]*>.*?<strong>([\d.]+)</strong>.*?class="card-title">(.*?)</h3>', idx, flags=re.S)
MODELS = {n: {'t': re.sub('<[^>]+>', '', t), 'href': h} for h, n, t in cards}
num = {h.split('/')[1]: n for h, n, t in cards}

docs = {}
for f in glob.glob(os.path.join(ROOT, 'models', '*.html')):
    s = open(f, encoding='utf-8').read()
    a = s.find('class="docs-content"')
    if a < 0 or os.path.basename(f) not in num: continue
    d = re.sub(r'<script.*?</script>|<section id="sec-refs".*?</section>', '', s[a:], flags=re.S)
    d = re.sub(r'data-tex="[^"]*"', '', d)
    docs[num[os.path.basename(f)]] = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', d)))

LET = r'[^\W\d_]'
def rx(p):
    p = p.replace('\\p{L}', LET).replace('@', LET + '*')
    return re.compile(r'(?<!' + LET + ')(?:' + p + r')(?!' + LET + ')', re.I)

key = lambda n: [int(x) for x in n.split('.')]
ids = {e['id'] for e in E}
for e in E:
    for s in e['see']:
        if s not in ids: print('УВАГА: невідоме посилання', e['id'], '→', s)
    rs = [rx(p) for p in e['match']]
    ms = {n for n, t in docs.items() if n not in e['skip'] and any(r.search(t) for r in rs)} | set(e['home'])
    e['models'] = sorted(ms, key=key)

out = {'cats': [{'id': a, 't': b} for a, b in CATS], 'models': MODELS, 'terms': []}
for e in E:
    out['terms'].append({k: e[k] for k in ['id', 'term', 'en', 'cat', 'short', 'body', 'tex', 'see', 'models', 'match', 'home', 'skip'] if e.get(k) not in (None, [], '')})
js = ('/* Глосарій віртуальної лабораторії: визначення термінів, узгоджені з документацією моделей.\n'
      '   Згенеровано з tools/glossary/gloss_data.py (python3 tools/glossary/build_glossary.py) — правте там.\n'
      '   «@» у шаблонах пошуку — будь-які літери (закінчення слова).\n'
      '   Використовують сторінка glossary.html і підказки в документації моделей (js/common.js). */\n'
      'window.LAB_GLOSSARY = ' + json.dumps(out, ensure_ascii=False) + ';\n')
open(os.path.join(ROOT, 'js', 'glossary.js'), 'w', encoding='utf-8').write(js)
print('js/glossary.js:', len(E), 'термінів,', sum(len(e['models']) for e in E), 'посилань на моделі')
