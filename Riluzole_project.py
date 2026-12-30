"""Run beside AD_rank.py with the four original exports in Downloads or pass their folder."""
import AD_rank as a
from pathlib import Path
from xml.etree import ElementTree as X
from html import escape
out=Path(__file__).resolve().parent
ot=a.rows('OpenTargets_Alzheimer_Genes.tsv.tsv')
assert {r['symbol'] for r in ot[:23]}==a.genes==set(a.degree)
# SwissTargetPrediction human job 557627644, display order. Complexes expanded.
targets='SLC6A2 DYRK1A QPCT MPI IDO1 AR USP30 HDAC6 ITK APP PSMB8 ACHE BCHE CSNK1D SCD CASP2 INSR HDAC1 CSF1R MAOB CA2 CA1 PDE4B PARP2 CA12 MAOA NOS1 HTR2C PIK3CG DRD2 PIK3CD DYRK1B KCNQ2/KCNQ3 CA7 DRD3 CA9 SIGMAR1 DHODH LRRK2 FLT3 EPHX2 PI4KB CA5B CA14 CA5A CA6 CA4 HCRTR1 PIK3CA PDK1 TNKS2 PARP10 HTR1A NSD1 ABL1 KIT HCRTR2 AURKB PARP1 PDGFRB KDR KCNH2 WNT3A PDE10A MET ADORA2A PDGFRA HPGDS DGAT1 DYRK2 CHRNA7 PIK3CB ALOX5 EBP GRIN2B HDAC8 KDM1A XIAP TEK CA13 PI4KA ACACB MAPT HSD17B2 HSD17B1 TNKS HSD17B10 CNR1 FSCN1 PARP15 ADORA1 DRD4 GHSR HTR7 ACP1 CCR3 P2RX7 OGA GSK3B GRIA1/CACNG8'.split()
assert len(targets)==100
hits={g:i for i,t in enumerate(targets,1) for g in t.split('/') if g in a.genes}
pr=dict(APP=.08194955727839555,ACHE=.07710667342649886,BCHE=.07710667342649886,GRIN2B=.02544889575013118)
assert hits.keys()==pr.keys()
print(hits)
root=X.Element('graphml',xmlns='http://graphml.graphdrawing.org/xmlns')
for key,scope,typ in [('name','node','string'),('kind','node','string'),('interaction','edge','string'),('probability','edge','double'),('string_score','edge','double'),('globalScore','edge','double')]:
    X.SubElement(root,'key',id=key,**{'for':scope,'attr.name':key,'attr.type':typ})
graph=X.SubElement(root,'graph',edgedefault='undirected',id='AD')
def data(el,key,val): X.SubElement(el,'data',key=key).text=str(val)
for g in sorted(a.genes|{'Riluzole','Alzheimer_disease'}):
    n=X.SubElement(graph,'node',id=g)
    data(n,'name',g.replace('_',' '))
    data(n,'kind','predicted overlap' if g in hits else 'protein' if g in a.genes else 'drug' if g=='Riluzole' else 'disease')
def edge(x,y,rel,key,v):
    e=X.SubElement(graph,'edge',source=x,target=y)
    data(e,'interaction',rel);data(e,key,v)
for r in a.edges: edge(r['#node1'],r['node2'],'STRING association','string_score',r['combined_score'])
for r in ot[:23]: edge('Alzheimer_disease',r['symbol'],'Open Targets association','globalScore',r['globalScore'])
for g in hits: edge('Riluzole',g,'SwissTargetPrediction hypothesis','probability',pr[g])
file=out/'Riluzole.graphml'
X.ElementTree(root).write(file,encoding='utf-8',xml_declaration=True)
assert len(X.parse(file).findall('.//{*}edge'))==84
html="""<!doctype html><meta charset=utf-8><title>Alzheimer’s disease and riluzole</title>
<style>body{max-width:850px;margin:4% auto;padding:0 4%;font:17px/1.55 Georgia;color:#183446}h1,h2,b,th{font-family:Arial}h2,a{color:#00695d}table{width:100%;border-collapse:collapse;font:15px/1.5 Arial}td,th{padding:6px;text-align:left;border-bottom:1px solid #bccece}th{background:#e4f2ef}tr{break-inside:avoid}svg{width:100%}h2{break-after:avoid}small{color:#52636d}</style>
<small>B.TECH BIOTECHNOLOGY &nbsp; / &nbsp; COMPUTATIONAL STUDY</small>
<h1>Network pharmacology based identification of repurposable drug candidates for Alzheimer’s disease</h1>
<p><b>Selected candidate — Riluzole.</b> The strongest rationale is its potential to influence glutamate signalling. Four matches emerged from the human target screen, all with low scores. Clinical benefit remains uncertain.</p>
<h2>1. From genes to a network</h2>
<p>We compared the HGNC file with 13,367 Open Targets records. The first 23 entries matched the approved gene set. The original reason for stopping at 23 was undocumented. We removed the header “symbol” and preferred the exact GRIN1 match over the GPRIN1 alias. HFE and SLC6A3 had no edges in the export. The other 21 proteins formed one component with 57 undirected associations. Mean degree was 5.43.</p>
<p>Degree counts neighbours. Betweenness measures how frequently a protein lies on shortest paths. Closeness measures how easily it can reach the others. APP led all three. Filtering saved edges at 0.80 left 46 edges. At 0.90, 36 remained and APP tied with seven GRIN proteins at degree six. Hub status depends on the threshold.</p>
<h2>2. Which biological processes stood out?</h2>
<p>Selected STRING results from the archived enrichment screenshots, using FDR below 0.05 and relevance to the question. FDR accounts for multiple tests. Enrichment alone cannot show whether signalling increases or decreases.</p>
<table><tr><th>Source</th><th>Term</th><th>FDR</th></tr>
<tr><td>GO</td><td>Ionotropic glutamate receptor signalling</td><td>7.17 × 10⁻¹⁶</td></tr><tr><td>GO</td><td>Amyloid precursor protein metabolism</td><td>8.23 × 10⁻¹⁰</td></tr><tr><td>KEGG</td><td>Alzheimer disease (hsa05010)</td><td>4.22 × 10⁻¹⁵</td></tr><tr><td>Reactome</td><td>NMDA receptor assembly and cell surface presentation</td><td>2.36 × 10⁻¹⁰</td></tr></table>
<h2>3. Why riluzole?</h2>
<p>DrugCentral provided initial AChE leads. Donepezil already treats AD symptoms. After dropping the enzyme assay, we focused on glutamate signalling. The exploratory screen awarded one point each for glutamate modulation, a published randomised AD study and a favourable AD brain imaging endpoint in the reviewed sources. Riluzole scored 3, lamotrigine 2 and lacosamide 0. A zero indicates missing qualifying evidence in this review. The last two criteria can reward the same trial twice. Without imaging, riluzole and lamotrigine tied. This retrospective comparison favours prior evidence over novelty.</p>
<p>The <a href="https://academic.oup.com/brain/article/144/12/3742/6305835">50-person pilot trial</a> found less decline in regional brain glucose metabolism over six months. The other primary marker, N-acetylaspartate, showed no change. The trial lacked power to establish cognitive benefit. A <a href="https://pubmed.ncbi.nlm.nih.gov/18036519/">rat transporter study</a> supports an indirect mechanism through glutamate uptake. See also <a href="https://pubmed.ncbi.nlm.nih.gov/9660108/">lamotrigine</a> and <a href="https://clinicaltrials.gov/study/NCT05969054">lacosamide registration</a>.</p>
<h2>4. Drug and disease overlap</h2>
<p>We submitted <a href="https://pubchem.ncbi.nlm.nih.gov/compound/5070">PubChem CID 5070</a> as C1=CC2=C(C=C1OC(F)(F)F)SC(=N2)N to <a href="https://www.swisstargetprediction.ch/result.php?job=557627644&organism=Homo_sapiens">SwissTargetPrediction</a> for humans. We compared all 100 rows, including subunits of two complexes. SLC6A2, the leading prediction, was absent from the disease panel.</p>
<svg viewBox="0 0 780 235" font-family="Arial" font-size="16" text-anchor="middle">"""
for i,g in enumerate(hits):
    y=30+i*52
    html+=f'<path d="M140 108 L340 {y}" stroke="#ac5819" stroke-dasharray="6 4"/><path d="M440 {y} L620 108" stroke="#217a78"/><text x="390" y="{y+5}">{g}</text>'
html+='<text x="90" y="113">Riluzole</text><text x="690" y="113">Alzheimer’s</text><text x="200" y="230" fill="#ac5819">Dashed = prediction</text><text x="570" y="230" fill="#217a78">Solid = disease association</text></svg><table><tr><th>Protein</th><th>Display position</th><th>Model probability</th><th>Degree</th></tr>'
for g,i in hits.items(): html+=f'<tr><td>{g}</td><td>{i}</td><td>{pr[g]:.5f}</td><td>{a.degree[g]}</td></tr>'
html+="""</table><p>Four of 21 connected proteins overlapped. Three remained at a descriptive cutoff of 0.05 and none at 0.10. These cutoffs test sensitivity and have no validated clinical meaning. GRIN2B gives a weak link to the NMDA pathway. Direct binding remains unconfirmed.</p>
<h2>5. Exposure and safety</h2>
<p><a href="https://www.swissadme.ch/">SwissADME</a> returned molecular weight 234.20 g/mol, consensus log P 2.78, TPSA 76.38 Å², high GI absorption, predicted BBB passage and zero Lipinski violations. The bioavailability score of 0.55 is a model score. The <a href="https://www.medicines.org.uk/emc/product/10060/smpc">product information</a> supports brain penetration.</p>
<p><a href="https://tox.charite.de/protox3/index.php?site=direct_load&amp;id=17254679691607&amp;models=dili,neuro,carcino,immuno,mutagen,cyto,bbb">ProTox 3.0</a> classified liver toxicity (0.87), neurotoxicity (0.81), carcinogenicity (0.52), mutagenicity (0.58) and BBB passage (0.92) as active. Immunotoxicity (0.90) and cytotoxicity (0.65) were inactive. These values describe model classifications. Human liver injury is a <a href="https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=dd432c13-389e-46b3-8891-0cf1a58800ff">documented risk</a>. No clinical safety or efficacy conclusion follows from this screen.</p>
<h2>6. Network data for review</h2><p>Open Riluzole.graphml in Cytoscape using File → Import → Network from File. Its 25 nodes and 84 edges include the disease and drug. Centrality below uses only the original protein network. Dashes denote isolates excluded from centrality calculations.</p><table><tr><th>Symbol</th><th>Open Targets score</th><th>Degree</th><th>Betweenness</th><th>Closeness</th></tr>"""
for r in ot[:23]:
    g=r['symbol']; vals=[g,round(float(r['globalScore']),4),a.degree[g],*[round(m[g],4) if g in m else '—' for m in (a.bc,a.cc)]]
    html+='<tr>'+''.join(f'<td>{v}</td>' for v in vals)+'</tr>'
html+='</table><h2>Prediction record</h2><p>Human targets in displayed order. Slashes indicate complexes.</p><p>'+', '.join(targets)+'</p>'
(out/'AD_results.html').write_text(html,encoding='utf-8')
