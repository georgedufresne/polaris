import sys, xml.etree.ElementTree as ET
ns={'a':'http://www.w3.org/2005/Atom'}
for f in sys.argv[1:]:
    r=ET.parse(f).getroot()
    for e in r.findall('a:entry',ns):
        i=e.find('a:id',ns).text.split('/abs/')[-1]
        t=' '.join(e.find('a:title',ns).text.split())
        p=e.find('a:published',ns).text[:10]
        a=e.findall('a:author',ns); au=a[0].find('a:name',ns).text if a else ''
        print(p,i,au,'|',t[:140])
