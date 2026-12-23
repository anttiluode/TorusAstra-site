"""Build both offline-capable experiment pages from their CSV results."""
import csv,json
from pathlib import Path
base=Path(__file__).resolve().parent
for folder,title,files in [('lockchainastra','LockChainAstra',['counts','field_summary','routes']),('relativityastra','RelativityAstra',['sweep','fine','boost'])]:
    root=base/folder
    data={}
    for file in files:
        with (root/(file+'.csv')).open() as f:
            data[file]=list(csv.DictReader(f))
    shell=(base/'experiment.template').read_text(encoding='utf8')
    content=(root/'viewer.template').read_text(encoding='utf8')
    links=''.join(f'<a href="{file}.csv">{file.replace("_"," ")} CSV</a>' for file in files)
    html=shell.replace('TITLE',title).replace('FOLDER',folder).replace('LINKS',links).replace('CONTENT',content).replace('DATA_HERE',json.dumps(data,separators=(',',':')))
    (root/'index.html').write_text(html,encoding='utf8')
