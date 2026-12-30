"""Run with Python 3. Reads project exports from Downloads or a folder supplied as argument."""
import sys,csv
from pathlib import Path
from collections import defaultdict,deque
folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path.home()/'Downloads'
def rows(file,skip=0):
    with (folder/file).open(encoding='utf-8-sig') as f:
        for _ in range(skip): next(f)
        return list(csv.DictReader(f,delimiter=',' if file.endswith('csv') else '\t'))
h=rows('Alzheimer_Standardised_Genes.csv.csv',1)
genes={r['Approved symbol'] for r in h if r['Match type']=='Approved symbol'}
degree={r['#node']:int(r['node_degree']) for r in rows('string_node_degrees.tsv')}
print('HGNC unique mapped',len(genes),'unmapped',[r['Input'] for r in h if not r['Approved symbol']])
print('HGNC vs STRING differences',genes.symmetric_difference(degree))
edges=rows('Alzheimer_STRING_edges.tsv.tsv')
for cutoff in (0,.8,.9):
    g=defaultdict(set)
    for r in edges:
        if float(r['combined_score'])>=cutoff:
            a,b=r['#node1'],r['node2']
            g[a].add(b)
            g[b].add(a)
    if not cutoff:
        assert all(len(g.get(k,()))==v for k,v in degree.items())
        print('Isolates',sorted(set(degree)-set(g)))
    print('Minimum filter on saved edges',cutoff,len(g),'connected nodes',sum(map(len,g.values()))//2,'edges')
    print('Degree',sorted(((k,len(g[k])) for k in g),key=lambda x:-x[1]))
    if cutoff: continue
    # Unweighted Brandes centrality, excluding isolated proteins.
    bc=dict.fromkeys(g,0.0)
    cc={}
    for s in g:
        q=deque([s]); order=[]; pred=defaultdict(list); d={s:0}; paths=defaultdict(int); paths[s]=1
        while q:
            v=q.popleft(); order.append(v)
            for w in g[v]:
                if w not in d: d[w]=d[v]+1; q.append(w)
                if d[w]==d[v]+1: paths[w]+=paths[v]; pred[w].append(v)
        assert len(d)==len(g)
        cc[s]=(len(g)-1)/sum(d.values())
        dep=defaultdict(float)
        for w in reversed(order):
            for v in pred[w]: dep[v]+=paths[v]*(1+dep[w])/paths[w]
            if w!=s: bc[w]+=dep[w]/((len(g)-1)*(len(g)-2))
    print('Protein degree betweenness closeness')
    for k in sorted(g,key=cc.get,reverse=True): print(k,len(g[k]),round(bc[k],4),round(cc[k],4))
# Exploratory manual literature coding. Zero means no qualifying evidence in this small set.
# One point each for glutamate modulation, published randomized AD study,
# and a favorable AD brain imaging endpoint. These are not independent.
# Riluzole https://academic.oup.com/brain/article/144/12/3742/6305835
# Lamotrigine https://pubmed.ncbi.nlm.nih.gov/9660108/
# Lacosamide https://clinicaltrials.gov/study/NCT05969054 (registration only)
data={'Riluzole':(1,1,1),'Lamotrigine':(1,1,0),'Lacosamide':(0,0,0)}
for n in (3,2):
    print('Criteria retained',n, {k:sum(v[:n]) for k,v in data.items()})
