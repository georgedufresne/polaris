import sys, urllib.request, urllib.parse, xml.etree.ElementTree as ET
ns={'a':'http://www.w3.org/2005/Atom'}
for q in sys.argv[1:]:
    u="https://export.arxiv.org/api/query?"+urllib.parse.urlencode({'search_query':q,'max_results':6})
    t=ET.fromstring(urllib.request.urlopen(u,timeout=30).read())
    print('##',q)
    for e in t.findall('a:entry',ns):
        au=[a.find('a:name',ns).text for a in e.findall('a:author',ns)][:2]
        print(' ',e.find('a:id',ns).text.split('/')[-1], e.find('a:published',ns).text[:4], au, ' '.join(e.find('a:title',ns).text.split())[:110])
