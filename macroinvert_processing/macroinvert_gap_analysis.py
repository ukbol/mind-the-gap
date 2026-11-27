#!/usr/bin/env python3
"""
macroinvert_gap_analysis.py - COI barcode gap analysis for freshwater macroinvertebrate
taxon lists (freshbase, RICT TL1-5, morphological sample identifications), mapped to UKSI.

Written for the 2026 UKCEH DNA macroinvertebrates work order. See README.md in this folder.
Author: Ben Price / Claude, 2026-10-22
"""
import argparse, sys
import pandas as pd, sqlite3, re, os
from collections import defaultdict

ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('--uksi-db',required=True,help='UKSI SQLite database built by uksi_processing (e.g. uksi_processing/uksi_db/20260915/uksi.db)')
ap.add_argument('--gap',required=True,help='BOLD COI gap analysis TSV from gap_analysis.py (e.g. final_result/2026-09-15_bold_coi_gap_analysis.tsv)')
ap.add_argument('--rict',required=True,help='RICT taxon list TSV (columns incl. Taxonomic Level, NBN_Code, NBN_Name, Maitland_*, Furse_*)')
ap.add_argument('--morpho',required=True,help='Morphological identifications TSV (columns Taxon, Phylum, Class, Order, Family, WHPT_Family)')
ap.add_argument('--ea',default=None,help='Optional EA identification-level TSV (Row, Phylum, Class, Order/Subclass, Taxonomic group, BAU, WHPT, LIFE levels) - adds analysis 4')
ap.add_argument('--output',required=True,help='Output .xlsx workbook')
ap.add_argument('--col-cache',default=None,help='JSON cache of Catalogue of Life API responses (default: col_cache.json beside this script)')
ap.add_argument('--offline',action='store_true',help='Do not query Catalogue of Life; use the cache only')
ap.add_argument('--diagnostics',action='store_true',help='Print mapping diagnostics (unmatched, unassessable, ambiguous units)')
args=ap.parse_args()

OUT=args.output
con=sqlite3.connect(args.uksi_db)
rd=lambda f: pd.read_csv(f,sep='\t',dtype=str,encoding_errors='replace',low_memory=False)
gap=rd(args.gap); rict=rd(args.rict); mor=rd(args.morpho)
DB=args.uksi_db
for d in (gap,rict,mor):
    for c in d.columns: d[c]=d[c].str.strip()
taxa=pd.read_sql("select * from taxa",con)
names=pd.read_sql("select TAXON_VERSION_KEY,TAXON_NAME,TAXON_AUTHORITY,LANGUAGE,RANK,NAME_STATUS,NAME_TYPE,DEPRECATED_DATE,RECOMMENDED_SCIENTIFIC_NAME,RECOMMENDED_TAXON_VERSION_KEY from names",con)
fbset=set(pd.read_sql("select resolved_tvk from freshbase_resolved",con).resolved_tvk.dropna())
ukset=set(pd.read_sql("select resolved_tvk from ukceh_freshwater_resolved",con).resolved_tvk.dropna())
fbt=pd.read_sql("select * from freshbase_resolved",con)

# ---------- UKSI lookups ----------
taxa['nonred']=taxa.REDUNDANT_FLAG.fillna('').eq('')
tx=taxa[taxa.nonred].set_index('TAXON_VERSION_KEY')
txa=taxa.set_index('TAXON_VERSION_KEY')
lin=tx.LINEAGE.to_dict(); lin_all=txa.LINEAGE.to_dict(); rank=txa.RANK.to_dict(); tname=txa.TAXON_NAME.to_dict()
orgk=txa.ORGANISM_KEY.to_dict(); tauth=txa.TAXON_AUTHORITY.fillna('').to_dict(); redundant=set(txa.index[~txa.nonred])
lin2tvk={v:k for k,v in lin_all.items() if v}
lin2tvk.update({v:k for k,v in lin.items() if v})
ANIM=lin[tx.index[tx.TAXON_NAME=='Animalia'][0]]
fw_uksi=set(taxa.loc[taxa.FRESHWATER.fillna('').str.upper().eq('Y'),'TAXON_VERSION_KEY'])
rec_of=names.set_index('TAXON_VERSION_KEY').RECOMMENDED_TAXON_VERSION_KEY.to_dict()
name_of=names.set_index('TAXON_VERSION_KEY').TAXON_NAME.to_dict()
la=names[names.LANGUAGE=='la'].copy()
normk=lambda s: re.sub(r'\s+',' ',re.sub(r'\(.*?\)','',str(s))).strip().lower()
la['k']=la.TAXON_NAME.str.lower().str.strip(); la['nk']=la.TAXON_NAME.map(normk)
idx=la.groupby('k').RECOMMENDED_TAXON_VERSION_KEY.apply(lambda s: list(dict.fromkeys(s))).to_dict()
idx_n=la.groupby('nk').RECOMMENDED_TAXON_VERSION_KEY.apply(lambda s: list(dict.fromkeys(s))).to_dict()
recset=la.groupby('RECOMMENDED_TAXON_VERSION_KEY').apply(lambda d: set(d.k)|set(d.nk),include_groups=False).to_dict()
syn=la[la.TAXON_VERSION_KEY!=la.RECOMMENDED_TAXON_VERSION_KEY]
syn_str=syn.assign(s=(syn.TAXON_NAME+' '+syn.TAXON_AUTHORITY.fillna('')).str.strip()).groupby('RECOMMENDED_TAXON_VERSION_KEY').s.apply(lambda x:' | '.join(sorted(set(x)))).to_dict()

def ancestors(t):
    L=lin_all.get(t); out={}
    if not L: return out
    parts=L.strip('\\').split('\\')
    for i in range(1,len(parts)+1):
        a=lin2tvk.get('\\'.join(parts[:i])+'\\')
        if a and rank[a] not in out: out[rank[a]]=tname[a]
    return out

# ---------- gap table ----------
CAT={'no_records':'Missing (no BOLD records)','valid_name':'Barcoded - valid name',
     'shared_bin_species':'Barcoded - BIN shared with other species','shared_bin_interim':'Barcoded - BIN shared with interim name',
     'synonym_only':'Barcoded - synonym only','valid_and_synonym':'Barcoded - valid name and synonym'}
g=gap.copy()
g['gap_category']=g.species_status.map(CAT).fillna(g.species_status)
g['barcoded']=g.species_status.ne('no_records')
g['uksi_synonyms']=g.taxon_version_key.map(syn_str)
g['fw_freshbase']=g.freshbase.eq('Y')|g.taxon_version_key.isin(fbset)
g['fw_ukceh']=g.ukceh_freshwater_list.eq('Y')|g.taxon_version_key.isin(ukset)
g['fw_uksi']=g.freshwater.eq('Y')|g.taxon_version_key.isin(fw_uksi)
g['fw_any']=g.fw_freshbase|g.fw_ukceh|g.fw_uksi
g['LIN']=g.taxon_version_key.map(lin)
gi=g.set_index('taxon_version_key')
ga=g[g.LIN.notna()].reset_index(drop=True)
GCOLS=['taxon_version_key','organism_key','phylum_division','class','order','family','genus','taxon_name','taxon_authority','taxon_rank',
       'synonyms','uksi_synonyms','other_names','non_native_flag','fw_freshbase','fw_ukceh','fw_uksi','gap_category','species_status',
       'bags_grade','issues','number_records','gb_records','bin_uris','otu_ids']

# ---------- descendants / freshwater ----------
_dc={}
def desc_one(t):
    if t in _dc: return _dc[t]
    L=lin.get(t)
    if not L: _dc[t]=set(); return _dc[t]
    sub=ga[ga.LIN.str.startswith(L,na=False)]
    _dc[t]=set(sub.loc[sub.fw_any|(sub.taxon_version_key==t),'taxon_version_key'])
    return _dc[t]
def desc(tvks):
    out=set()
    for t in tvks: out|=desc_one(t)
    return out
def has_fw(t): return len(desc_one(t))>0 or t in fw_uksi or t in fbset or t in ukset

def exp_rank(n):
    w=n.split()
    if len(w)==2 and w[1].startswith('('): return 'Subgenus'
    if len(w)==1:
        for suf,r in (('idae','Family'),('inae','Subfamily'),('ini','Tribe'),('oidea','Superfamily')):
            if n.endswith(suf): return r
        return 'Genus'
    return 'Species'

def lookup(name):
    k=name.lower().strip()
    if k in idx: return idx[k],'exact'
    if normk(name) in idx_n: return idx_n[normk(name)],'parentheses stripped'
    return [],''

def choose(cands,name,family=None):
    cands=[c for c in cands if c in rank]
    if not cands: return None,''
    nm_=name.strip()
    er=exp_rank(nm_ if re.match(r'^\S+ \([A-Z][a-z]+\)$',nm_) else normk(nm_))
    famL=[]
    if isinstance(family,str) and family:
        famL=[lin[c] for c in idx.get(family.lower(),[]) if c in lin and rank.get(c)=='Family' and lin[c].startswith(ANIM)]
    def sc(c):
        s=0; L=lin_all.get(c) or ''
        if L.startswith(ANIM): s+=100
        if c not in redundant: s+=60
        if famL and any(L.startswith(f) for f in famL): s+=40
        if has_fw(c): s+=20
        if rank[c]==er: s+=10
        if tname[c].lower()==name.lower().strip(): s+=5
        return s
    ss=sorted(((sc(c),c) for c in cands),key=lambda x:-x[0])
    top=[c for s,c in ss if s==ss[0][0]]
    note='' if len(top)==1 else 'AMBIGUOUS, first chosen of: '+'; '.join(f'{tname[c]} [{rank[c]}] {c}' for c in top)
    return top[0],note

def slash_members(n):
    n=re.sub(r'\s+(agg\.?|aggregate|s\.l\.|sens\.? ?lat\.?)\s*$','',n.strip(),flags=re.I).replace(' or ','/')
    w=n.split()
    if len(w)==1 and '/' in w[0]: return w[0].split('/')
    if len(w)>=2 and '/' in n:
        gen=w[0]; eps=' '.join(w[1:]).split('/')
        return [f'{gen} {e.strip()}' if ' ' not in e.strip() or e.strip()[0].islower() else e.strip() for e in eps]
    return []

def resolve_name(name,family=None):
    """returns unit_tvks, member_tvks, method, note, unit_type"""
    n=name.strip(); notes=[]; unit=[]; members=[]; utype='simple'
    n2=re.sub(r'\s+(sp|spp|indet)\.?$','',n)
    if n2!=n: notes.append('trailing sp./spp. removed'); n=n2
    m_inc=re.match(r'^(.*?)\s*\(incl\.?\s*(.*?)\)?\s*$',n,re.I)
    m_grp=re.match(r'^(.*?)\s+(group|complex|gp\.?)\s*$',n,re.I)
    cands,how=lookup(n)
    if not cands and not m_inc and not m_grp and len(n.split())==2:
        import difflib
        gen=n.split()[0].lower()+' '
        pool=[k for k in idx if k.startswith(gen)]
        hit=difflib.get_close_matches(n.lower(),pool,n=1,cutoff=0.88)
        if hit: cands=idx[hit[0]]; how=f'fuzzy: "{hit[0]}"'; notes.append(f'fuzzy spelling match to {hit[0]}')
    method=f'name match ({how})' if cands else ''
    if cands:
        c,note=choose(cands,n,family)
        if c: unit=[c]; notes+= [note] if note else []
    if m_inc:
        utype='composite (incl.)'
        parts=[m_inc.group(1)]+[p.strip() for p in re.split(r',|&|\band\b',m_inc.group(2)) if p.strip()]
        for p in parts:
            cc,_=lookup(p); c,note=choose(cc,p,family) if cc else (None,'')
            if c: members.append(c)
            else: notes.append(f'component not found: {p}')
        if not unit: unit=list(dict.fromkeys(members)); method='name match (composite split into components)'
    elif m_grp:
        utype='group'
        nom=m_grp.group(1); cc,_=lookup(nom); c,note=choose(cc,nom,family) if cc else (None,'')
        if c:
            members.append(c)
            if not unit: unit=[c]; method='name match (group mapped to nominal taxon)'; notes.append(f'group mapped to nominal taxon {tname[c]}')
    if '/' in n or re.search(r'\bagg',n) or any(rank.get(u)=='Species aggregate' for u in unit):
        if utype=='simple': utype='aggregate / slash name'
        for src in [n]+[tname[u] for u in unit if '/' in tname.get(u,'')]:
            for p in slash_members(src):
                cc,_=lookup(p); c,_n=choose(cc,p,family) if cc else (None,'')
                if c: members.append(c)
    if not unit: method='UNMATCHED'
    members=[x for x in dict.fromkeys(members) if x not in unit]
    return unit,members,method,'; '.join(x for x in notes if x),utype

def resolve_rict(code,name):
    code=(code or '').strip()
    if code in rec_of:
        r=rec_of[code]
        if name.lower().strip() in recset.get(r,set()) or normk(name) in recset.get(r,set()):
            unit,members,_,note,ut=resolve_name(tname.get(r,name))
            if r not in rank: return [],[],'NBN code -> recommended TVK not in taxa table','',ut
            members=[x for x in members if x!=r]
            unit=[r]
            note2='' if code==r else f'NBN code is a non-recommended TVK; UKSI recommended name is {tname[r]}'
            return unit,members,'NBN code (UKSI TVK)',note2,ut
        pre=f'NBN code {code} is the UKSI TVK of unrelated taxon "{name_of.get(code)}"; resolved by name'
    elif code.startswith('<NEW'): pre='RICT <NEW-CODE> (no UKSI key); resolved by name'
    else: pre='NBN code not found in UKSI; resolved by name'
    unit,members,method,note,ut=resolve_name(name)
    return unit,members,method,'; '.join(x for x in [pre,note] if x),ut

# ---------- Catalogue of Life fallback for UKSI taxa with no current descendants ----------
import urllib.request, urllib.parse, json
CACHE=args.col_cache or os.path.join(os.path.dirname(os.path.abspath(__file__)),'col_cache.json')
import time, urllib.error
colc=json.load(open(CACHE)) if os.path.exists(CACHE) else {}
colc={k:v for k,v in colc.items() if 'error' not in v}     # never reuse failed calls
def colget(u):
    if u in colc: return colc[u]
    if args.offline: return {'error':'offline'}
    for attempt in range(8):                                   # ChecklistBank rate-limits (HTTP 429): back off and retry
        try:
            time.sleep(0.3)
            colc[u]=json.load(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'NHM-UKBOL'}),timeout=60)); return colc[u]
        except urllib.error.HTTPError as e:
            if e.code in (429,502,503,504): time.sleep(3*(attempt+1)); continue
            return {'error':str(e)}
        except Exception as e:
            time.sleep(3); err=str(e)
    return {'error':'gave up after retries'}
CLB='https://api.checklistbank.org/dataset/3LR/nameusage/search?'
def anc_tvk(t,rk):
    L=lin_all.get(t) or ''; parts=L.strip('\\').split('\\')
    for i in range(len(parts),0,-1):
        a=lin2tvk.get('\\'.join(parts[:i])+'\\')
        if a and rank.get(a)==rk and a in lin: return a
    return None
MANUAL={'hydracarina':'Hydrachnidiae','oribatei':'Oribatida','pyralidae':'Acentropinae'}   # informal / legacy-sense groups: Hydracarina = water mites; RICT Pyralidae = aquatic moths (now Crambidae: Acentropinae)
_colm={}
def col_members(t):
    if t in _colm: return _colm[t]
    nm=tname[t]; rk=(rank[t] or '').lower()
    if rk in ('subspecies','variety','form') and len(nm.split())>=2:
        sp=' '.join(nm.split()[:2]); cc,_=lookup(sp); c,_n=choose(cc,sp) if cc else (None,'')
        _colm[t]=([c] if c and desc_one(c) else [], f'infraspecific taxon assessed via parent species {sp}' if c else ''); return _colm[t]
    if nm.lower() in MANUAL:
        cc,_=lookup(MANUAL[nm.lower()]); c,_n=choose(cc,MANUAL[nm.lower()]) if cc else (None,'')
        _colm[t]=([c] if c and desc_one(c) else [], f'informal group mapped manually to UKSI {MANUAL[nm.lower()]}' if c else ''); return _colm[t]
    anchor=None
    for ar in ('Family','Order','Class','Phylum'):
        anchor=anc_tvk(t,ar)
        if anchor and anchor!=t: break
    if not anchor: _colm[t]=([],''); return _colm[t]
    m=re.match(r'^(\S+) \((\S+)\)$',nm)
    q,crank,need=(m.group(2),'subgenus',m.group(1)) if m else (nm,None,None)
    r=colget(CLB+urllib.parse.urlencode({'q':q,'limit':25,'content':'SCIENTIFIC_NAME'}))
    hit=None
    for x in r.get('result',[]):
        u=x['usage']; cl=[c['name'] for c in x.get('classification',[])]
        if u['name']['scientificName']!=q: continue
        if crank and u['name'].get('rank')!=crank: continue
        if need and need not in cl: continue
        if tname[anchor] not in cl: continue
        hit=u['accepted'] if u.get('status')!='accepted' and u.get('accepted') else u; break
    if not hit: _colm[t]=([],'no COL match'); return _colm[t]
    hid=hit['id']; aL=lin[anchor]; out=[]
    if rk in ('species','species aggregate','species group','species sensu lato'):
        acc=hit['name']['scientificName']; cc,_=lookup(acc)
        out=[c for c in cc if c in lin and lin[c].startswith(aL)]
    else:
        for want in (['species'] if crank or rk=='genus' else ['genus']):
            s=colget(CLB+urllib.parse.urlencode({'TAXON_ID':hid,'rank':want,'status':'accepted','limit':1000}))
            for x in s.get('result',[]):
                sn=x['usage']['name']['scientificName']; cc,_=lookup(sn)
                out+=[c for c in cc if c in lin and lin[c].startswith(aL) and desc_one(c)]
    out=list(dict.fromkeys(out))
    _colm[t]=(out,f'UKSI {tname[t]} has no current UKSI descendants; members taken from Catalogue of Life ({len(out)} UKSI taxa matched)' if out else 'COL matched but no UKSI members found')
    return _colm[t]

def enrich(unit,members,note):
    cov=list(dict.fromkeys(unit+members)); extra=[]; notes=[note] if note else []
    for t in cov:
        if not desc_one(t):
            em,n=col_members(t); extra+=em
            if n: notes.append(n)
    return list(dict.fromkeys(members+[e for e in extra if e not in unit])),'; '.join(notes)

# ---------- resolve RICT units ----------
j=lambda xs:'; '.join(xs)
def unit_record(unit,members,method,note,ut):
    members,note=enrich(unit,members,note)
    cov=list(dict.fromkeys(unit+members))
    anc=ancestors(unit[0]) if unit else {}
    return dict(unit_type=ut,match_method=method,match_note=note,
        uksi_recommended_tvk=j(unit),uksi_recommended_name=j(tname[u] for u in unit),uksi_authority=j(tauth[u] for u in unit),
        uksi_rank=j(rank[u] for u in unit),uksi_organism_key=j(orgk[u] if isinstance(orgk[u],str) else '' for u in unit),
        uksi_redundant_flag=j('Y' if u in redundant else '' for u in unit),
        member_tvks=j(members),member_names=j(tname[m] for m in members),
        uksi_phylum=anc.get('Phylum',''),uksi_class=anc.get('Class',''),uksi_order=anc.get('Order',''),uksi_family=anc.get('Family',''),
        COVX=cov)
TL=rict['Taxonomic Level']
ru=(rict.groupby(['Taxonomic Level','NBN_Code','NBN_Name'],as_index=False)
      .agg(Maitland_Code=('Maitland_Code','first'),Maitland_Name=('Maitland_Name','first'),Furse_Code=('Furse_Code','first'),Furse_Name=('Furse_Name','first')))
ru['TL']=ru['Taxonomic Level'].str.extract(r'^(TL\d)')[0]
_cache={}
recs=[]
for r in ru.itertuples():
    key=(r.NBN_Code,r.NBN_Name)
    if key not in _cache: _cache[key]=unit_record(*resolve_rict(r.NBN_Code,r.NBN_Name))
    recs.append(_cache[key])
ru=pd.concat([ru,pd.DataFrame(recs)],axis=1)
ru['uksi_name_for_NBN_code']=ru.NBN_Code.map(name_of)

# ---------- resolve morpho ----------
mrec=[unit_record(*resolve_name(t,f)) for t,f in zip(mor.Taxon,mor.Family)]
mu=pd.concat([mor.reset_index(drop=True),pd.DataFrame(mrec)],axis=1)
json.dump(colc,open(CACHE,'w'))
# provenance of every member list taken from Catalogue of Life / manual mappings (small, commit-friendly)
COLTSV=os.path.splitext(OUT)[0]+'_col_members.tsv'
pd.DataFrame([dict(uksi_tvk=t,uksi_name=tname[t],uksi_rank=rank[t],uksi_redundant='Y' if t in redundant else '',
    member_tvks='; '.join(m),member_names='; '.join(tname[x] for x in m),note=n) for t,(m,n) in _colm.items()]).to_csv(COLTSV,sep='\t',index=False)
for d in (ru,mu): d['SPX']=d.COVX.map(desc)
if args.diagnostics:
    print(ru.match_method.value_counts()); print(mu.match_method.value_counts())
    e=ru[ru.SPX.map(len)==0].drop_duplicates('NBN_Name'); print('RICT units with no species:',len(e)); print(e[['TL','NBN_Name','match_method','uksi_recommended_name','uksi_rank','match_note']].to_string())
    e=mu[mu.SPX.map(len)==0]; print('Morpho with no species:',len(e)); print(e[['Taxon','Family','match_method','uksi_recommended_name','uksi_rank','match_note']].to_string())
    a=mu[mu.match_note.str.contains('AMBIG')]; print(a[['Taxon','Family','uksi_recommended_name','uksi_rank','match_note']].to_string())
    a=ru[ru.match_note.str.contains('AMBIG|fuzzy|Catalogue')].drop_duplicates('NBN_Name'); print(a[['NBN_Name','uksi_recommended_name','uksi_rank','member_names','match_note']].to_string(max_colwidth=80))

# =====================================================================
# OUTPUT TABLES
# =====================================================================
YN=lambda b:'Y' if b else ''
def gap_block(tvks):
    d=gi.loc[[t for t in tvks if t in gi.index]].reset_index()
    for c in ('fw_freshbase','fw_ukceh','fw_uksi'): d[c]=d[c].map(YN)
    return d[GCOLS]
STATS=['no_records','valid_name','valid_and_synonym','synonym_only','shared_bin_species','shared_bin_interim']
def cover(sp):
    s=gi.loc[[t for t in sp if t in gi.index]]; st=s.species_status
    out={'n_fw_species_uksi':len(s),'n_barcoded':int((st!='no_records').sum())}
    for k in STATS: out['n_'+k]=int((st==k).sum())
    out['covered_any_barcoded_descendant']=('Y' if out['n_barcoded'] else 'N') if len(s) else 'No UKSI species in gap file'
    if len(s)==1:
        out['single_species_gap_category']=s.gap_category.iloc[0]; out['single_species_bags_grade']=s.bags_grade.iloc[0]
    else: out['single_species_gap_category']=''; out['single_species_bags_grade']=''
    out['missing_species']='; '.join(sorted(s.taxon_name[st=='no_records']))[:32000]
    out['interim_bin_species']='; '.join(sorted(s.taxon_name[st=='shared_bin_interim']))[:32000]
    out['barcoded_species']='; '.join(sorted(s.taxon_name[st!='no_records']))[:32000]
    return out
MAPCOLS=['unit_type','match_method','match_note','uksi_recommended_tvk','uksi_recommended_name','uksi_authority','uksi_rank','uksi_organism_key',
         'uksi_redundant_flag','member_tvks','member_names','uksi_phylum','uksi_class','uksi_order','uksi_family']
RICTCOLS=['TL','Taxonomic Level','NBN_Code','NBN_Name','uksi_name_for_NBN_code','Maitland_Code','Maitland_Name','Furse_Code','Furse_Name']
ru=ru.sort_values(['TL','NBN_Name']).reset_index(drop=True)
cv=pd.DataFrame([cover(s) for s in ru.SPX]); s2b=pd.concat([ru[RICTCOLS+MAPCOLS],cv],axis=1)
mor_cols=['Taxon','Phylum','Class','Order','Family','WHPT_Family']
cvm=pd.DataFrame([cover(s) for s in mu.SPX]); s3u=pd.concat([mu[mor_cols+MAPCOLS],cvm],axis=1)

# 2a long + unique
rows=[]
for r in ru.itertuples():
    for s in sorted(r.SPX): rows.append((r.TL,r.NBN_Code,r.NBN_Name,r.uksi_recommended_tvk,r.uksi_recommended_name,r.uksi_rank,s))
lg=pd.DataFrame(rows,columns=['TL','RICT_NBN_Code','RICT_NBN_Name','RICT_unit_uksi_tvk','RICT_unit_uksi_name','RICT_unit_rank','taxon_version_key'])
gb=gap_block(set(lg.taxon_version_key))
s2a_long=lg.merge(gb,on='taxon_version_key',how='left')
TLS=['TL1','TL2','TL3','TL4','TL5']
u=lg.groupby('taxon_version_key').agg(n_RICT_units=('RICT_NBN_Name','nunique'),RICT_units=('RICT_NBN_Name',lambda x:'; '.join(sorted(set(x)))))
lgs={t:set(lg.taxon_version_key[lg.TL==t]) for t in TLS}
for t in TLS: u['in_'+t]=u.index.map(lambda k,t=t: YN(k in lgs[t]))
s2a=gb.merge(u.reset_index(),on='taxon_version_key',how='left')

# morpho species unique
mrows=[(r.Taxon,s) for r in mu.itertuples() for s in r.SPX]
ml=pd.DataFrame(mrows,columns=['Morpho_taxon','taxon_version_key'])
mg=ml.groupby('taxon_version_key').Morpho_taxon.agg(lambda x:'; '.join(sorted(set(x)))).rename('Morpho_taxa')
s3s=gap_block(set(ml.taxon_version_key)).merge(mg.reset_index(),on='taxon_version_key',how='left')

# reported-as-species sets (unit itself, or members, at species level)
rict_rep={t:{x for cov in ru.COVX[ru.TL==t] for x in cov if x in gi.index} for t in TLS}
mor_rep={x for cov in mu.COVX for x in cov if x in gi.index}

# 1 freshbase
fbg=g[g.freshbase.eq('Y')].copy()
for c in ('fw_freshbase','fw_ukceh','fw_uksi'): fbg[c]=fbg[c].map(YN)
lgs={t:set(lg.taxon_version_key[lg.TL==t]) for t in TLS}
for t in TLS:
    fbg[f'{t}_within_reported_taxon']=fbg.taxon_version_key.map(lambda k,t=t:YN(k in lgs[t]))
    fbg[f'{t}_reported_as_species']=fbg.taxon_version_key.map(lambda k,t=t:YN(k in rict_rep[t]))
mset=set(ml.taxon_version_key)
fbg['Morpho_within_reported_taxon']=fbg.taxon_version_key.map(lambda k:YN(k in mset))
fbg['Morpho_reported_as_species']=fbg.taxon_version_key.map(lambda k:YN(k in mor_rep))
rest=[c for c in gap.columns if c not in GCOLS]
LINKC=[c for c in fbg.columns if c.endswith('_within_reported_taxon') or c.endswith('_reported_as_species')]
s1=fbg[GCOLS+LINKC+rest]
miss=fbt[~fbt.resolved_tvk.isin(gap.taxon_version_key)]
extra=pd.DataFrame({'taxon_version_key':miss.resolved_tvk,'organism_key':miss.resolved_tvk.map(orgk),'phylum_division':miss.Phylum,'class':miss.Class,
    'order':miss.Order,'family':miss.Family,'genus':miss.Genus,'taxon_name':miss.resolved_tvk.map(tname),'taxon_rank':miss.resolved_tvk.map(rank),
    'uksi_synonyms':miss.resolved_tvk.map(syn_str),'fw_freshbase':'Y','gap_category':'Not in gap analysis (not a species/microspecies in UKSI, or redundant)'})
s1=pd.concat([s1,extra],ignore_index=True)

# =====================================================================
# 4. EA identification levels: Business-as-Usual (BAU), WHPT and LIFE
# =====================================================================
s4u=s4s=lk_e=None; SCHEMES=['BAU','WHPT','LIFE']
if args.ea:
    ea=pd.read_csv(args.ea,sep='\t',dtype=str,encoding='utf-8')
    ea=ea.apply(lambda s: s.str.replace('\xa0',' ').str.strip())
    ea.columns=['Row','Phylum','Class','Order','Group','BAU','WHPT','LIFE']
    ea['ea_note']=''
    dup=ea.duplicated('Group',keep='first')
    if dup.any(): print('EA list: dropped duplicate rows',ea.loc[dup,['Row','Group']].values.tolist())
    ea=ea[~dup].copy()
    ea.loc[ea.Group.eq('Ecnomidaea'),'ea_note']='source spelling "Ecnomidaea" corrected'
    ea['Group']=ea.Group.replace({'Ecnomidaea':'Ecnomidae'})
    for c in SCHEMES: ea[c]=ea[c].where(~ea[c].fillna('').isin(['N/A','NA','']),None)
    # LIFE-scored taxa absent from the EA list (Extence et al. 1999; RICT WFD72C App. II). "Agelinidae" in the
    # RICT table = Agelenidae, the former family of the water spider Argyroneta aquatica (now placed elsewhere in UKSI).
    ADD=[('Margaritiferidae','Mollusca','Bivalvia'),('Mysidae','Arthropoda','Crustacea'),('Talitridae','Arthropoda','Crustacea'),
         ('Chirocephalidae','Arthropoda','Crustacea'),('Triopsidae','Arthropoda','Crustacea'),('Argyroneta aquatica','Arthropoda','Arachnida')]
    ea=pd.concat([ea,pd.DataFrame([dict(Row=f'added_{i+1}',Phylum=p,Class=c,Group=n,LIFE='Family',
        ea_note='added: LIFE-scored (RICT WFD72C App. II) but absent from the EA list'+(' ("Agelinidae" = Agelenidae, water spider)' if n.startswith('Argyroneta') else ''))
        for i,(n,p,c) in enumerate(ADD)])],ignore_index=True)
    ea=ea.astype(object).where(ea.notna(),None)

    def clean_group(n):
        n=re.sub(r'\(\s*=\s*[^)]*\)','',n)                       # "(= synonym)"
        n=n.replace('(including','(incl.').replace('Pedicidae','Pediciidae')
        n=n.replace('(incl. non-native species)','(incl. Cambaridae)')  # EA sense: non-native crayfish (Procambarus, Faxonius)
        return re.sub(r'\s+',' ',n).strip()
    EXTRA={'Hydrobiidae':('Tateidae','EA sense: includes Tateidae (Potamopyrgus)')}
    grec={}; gsp={}
    for row in ea.itertuples():
        nm=clean_group(row.Group)
        unit,members,method,note,ut=resolve_name(nm)
        if row.Group in EXTRA:
            cc,_=lookup(EXTRA[row.Group][0]); c,_n=choose(cc,EXTRA[row.Group][0]) if cc else (None,'')
            if c: members=members+[c]; note='; '.join(x for x in [note,EXTRA[row.Group][1]] if x)
        rec=unit_record(unit,members,method,note,ut); grec[row.Group]=rec; gsp[row.Group]=set(desc(rec['COVX']))
    if 'Ancylidae' in gsp and 'Planorbidae' in gsp:     # EA/WHPT sense: Planorbidae excl. Ancylus group
        gsp['Planorbidae']-=gsp['Ancylidae']
        grec['Planorbidae']['match_note']='; '.join(x for x in [grec['Planorbidae']['match_note'],'Ancylus group (Ancylidae) species excluded'] if x)
    gen_of=gi.genus.to_dict()

    # --- Chironomidae: subfamily / tribe of each species from Catalogue of Life (by genus, falling back to species)
    def col_subfam_tribe(name):
        r=colget(CLB+urllib.parse.urlencode({'q':name,'limit':10,'content':'SCIENTIFIC_NAME'}))
        for x in r.get('result',[]):
            u=x['usage']; cl=[c['name'] for c in x.get('classification',[])]
            if u['name']['scientificName']!=name or 'Chironomidae' not in cl: continue
            sf=next((c for c in cl if c.endswith('inae')),''); tr=next((c for c in cl if c.endswith('ini')),'')
            sf={'Podominae':'Podonominae'}.get(sf,sf)      # COL misspelling
            return sf,tr
        return None
    # genera COL places directly under Chironomidae (no subfamily) - standard placements
    CHI_MANUAL={'Virgatanytarsus':('Chironominae','Tanytarsini'),'Stempellina':('Chironominae','Tanytarsini'),
                'Diplocladius':('Orthocladiinae',''),'Hydrosmittia':('Orthocladiinae',''),'Schineriella':('Tanypodinae','Pentaneurini')}
    CHI={}; _gc={}
    for s in gsp.get('Chironomidae',set()):
        gn=gen_of.get(s) or tname[s].split()[0]
        if gn not in _gc: _gc[gn]=col_subfam_tribe(gn)
        res=_gc[gn] if (_gc[gn] and _gc[gn][0]) else col_subfam_tribe(tname[s])
        if not (res and res[0]) and gn in CHI_MANUAL: res=CHI_MANUAL[gn]
        CHI[s]=res if res else ('','')
    def chi_unit(s):
        sf,tr=CHI.get(s,('',''))
        if sf=='Chironominae' and tr in ('Chironomini','Tanytarsini'): return tr,'Tribe'
        if sf: return sf,'Subfamily'
        return 'Chironomidae (subfamily not resolved in COL)','Family'
    json.dump(colc,open(CACHE,'w'))

    TIPG={'Tipula','Dicranota','Pedicia','Pilaria','Antocha','Eloeophila','Hexatoma'}
    PIS={'Pisidium','Euglesa','Odhneripisidium'}
    urows=[]
    def add_unit(scheme,row,lvl,ulevel,uname,utvk,S,note=''):
        rec=grec[row.Group]
        urows.append(dict(scheme=scheme,ea_row=row.Row,ea_phylum=row.Phylum,ea_class=row.Class,ea_order=row.Order,ea_group=row.Group,
            ea_level_scored=lvl,unit_level=ulevel,unit_name=uname,unit_tvk=utvk,unit_note=note,ea_note=row.ea_note,
            **{k:rec[k] for k in MAPCOLS},SPX=set(S)))
    for row in ea.itertuples():
        S=gsp[row.Group]; rec=grec[row.Group]
        for sc in SCHEMES:
            lvl=getattr(row,sc)
            if not isinstance(lvl,str) or not lvl: continue
            if sc=='BAU' and row.Group=='Sphaeriidae':
                pis={s for s in S if gen_of.get(s) in PIS}
                add_unit(sc,row,lvl,'Genus group','Pisidium s.l. (Pisidium, Euglesa, Odhneripisidium)','',pis,'EA: Pisidium identified to genus only')
                for s in sorted(S-pis,key=lambda k:tname[k]): add_unit(sc,row,lvl,'Species',tname[s],s,{s})
            elif sc=='BAU' and row.Group.startswith('Tipulidae'):
                sp_=[s for s in S if gen_of.get(s) in TIPG]
                for s in sorted(sp_,key=lambda k:tname[k]): add_unit(sc,row,lvl,'Species',tname[s],s,{s})
                add_unit(sc,row,lvl,'Family group','Tipulidae (incl. Limoniidae, Cylindrotomidae & Pediciidae) - other genera','',S-set(sp_),
                         'EA: family level except species of '+', '.join(sorted(TIPG)))
            elif sc=='BAU' and row.Group=='Chironomidae':
                grp=defaultdict(set)
                for s in S: grp[chi_unit(s)].add(s)
                for (u,ul),ss in sorted(grp.items()): add_unit(sc,row,lvl,ul,u,'',ss,'members assigned from Catalogue of Life classification')
            elif lvl.lower().startswith('species') and rec['uksi_rank'] not in ('Species',):
                if not S: add_unit(sc,row,lvl,'Family',row.Group,rec['uksi_recommended_tvk'],S,'no freshwater UKSI species found')
                for s in sorted(S,key=lambda k:tname[k]): add_unit(sc,row,lvl,'Species',tname[s],s,{s})
            else:
                add_unit(sc,row,lvl,lvl,row.Group,rec['uksi_recommended_tvk'],S)
    eu=pd.DataFrame(urows)
    s4u=pd.concat([eu.drop(columns=['SPX']),pd.DataFrame([cover(s) for s in eu.SPX])],axis=1)

    # unique species across the three schemes
    sprow=defaultdict(lambda: defaultdict(set))
    for r_ in eu.itertuples():
        for s in r_.SPX: sprow[s][r_.scheme].add(f'{r_.unit_name} [{r_.unit_level}]'); sprow[s]['ea_group'].add(r_.ea_group)
    e4=pd.DataFrame([{'taxon_version_key':s,'EA_group':'; '.join(sorted(d['ea_group'])),
        **{f'{sc}_unit':'; '.join(sorted(d[sc])) for sc in SCHEMES},**{f'in_{sc}':YN(len(d[sc])>0) for sc in SCHEMES}} for s,d in sprow.items()])
    CHIC={s:dict(chironomid_subfamily=v[0],chironomid_tribe=v[1]) for s,v in CHI.items()}
    s4s=gap_block(set(e4.taxon_version_key)).merge(e4,on='taxon_version_key',how='left')
    for k in ('chironomid_subfamily','chironomid_tribe'):
        s4s.insert(s4s.columns.get_loc('genus')+1 if k.endswith('family') else s4s.columns.get_loc('chironomid_subfamily')+1,k,
                   s4s.taxon_version_key.map(lambda t,k=k: CHIC.get(t,{}).get(k,'')))
    # add to freshbase sheet
    e4i=e4.set_index('taxon_version_key')
    for k in ('chironomid_subfamily','chironomid_tribe'):
        pos=s1.columns.get_loc('genus')+1 if k.endswith('family') else s1.columns.get_loc('chironomid_subfamily')+1
        s1.insert(pos,k,s1.taxon_version_key.map(lambda t,k=k: CHIC.get(t,{}).get(k,'')))
    for sc in SCHEMES:
        s1.insert(s1.columns.get_loc('Morpho_reported_as_species')+1+SCHEMES.index(sc),f'EA_{sc}_unit',
                  s1.taxon_version_key.map(lambda t,sc=sc: e4i[f'{sc}_unit'].get(t,'') if t in e4i.index else ''))
    lk_e=pd.DataFrame([dict(source='EA BAU/WHPT/LIFE identification levels',source_code=r_.Row,source_name=r_.Group,
        **{f'ea_{sc}':(getattr(r_,sc) if isinstance(getattr(r_,sc),str) else '') for sc in SCHEMES},ea_note=r_.ea_note,n_fw_species=len(gsp[r_.Group]),
        **{k:grec[r_.Group][k] for k in MAPCOLS}) for r_ in ea.itertuples()])
    print('EA units',s4u.groupby('scheme').covered_any_barcoded_descendant.value_counts().unstack(fill_value=0))
    print('chironomid units',eu[(eu.scheme=='BAU')&(eu.ea_group=='Chironomidae')][['unit_name','unit_level']].assign(n=eu.SPX.map(len)).to_string())

# linkage
lk_r=ru[RICTCOLS+MAPCOLS].rename(columns={'NBN_Code':'source_code','NBN_Name':'source_name'}).assign(source='RICT taxon list June 2020')
lk_m=mu[mor_cols+MAPCOLS].rename(columns={'Taxon':'source_name','Phylum':'source_phylum','Class':'source_class','Order':'source_order','Family':'source_family','WHPT_Family':'source_WHPT_family'}).assign(source='Morpho_data')
lk=pd.concat([lk_r,lk_m]+([lk_e] if lk_e is not None else []),ignore_index=True)
lk=lk[['source']+[c for c in lk.columns if c!='source']]

# synonyms
recs_all=set(s1.taxon_version_key)|set(s2a.taxon_version_key)|set(s3s.taxon_version_key)
for d in (ru,mu): recs_all|={x for c in d.COVX for x in c}
if s4s is not None:
    recs_all|=set(s4s.taxon_version_key)
    for r_ in grec.values(): recs_all|=set(r_['COVX'])
sy=la[la.RECOMMENDED_TAXON_VERSION_KEY.isin(recs_all)].copy()
sy['is_recommended_name']=(sy.TAXON_VERSION_KEY==sy.RECOMMENDED_TAXON_VERSION_KEY).map(YN)
sy=sy.rename(columns={'RECOMMENDED_TAXON_VERSION_KEY':'recommended_tvk','RECOMMENDED_SCIENTIFIC_NAME':'recommended_name','TAXON_VERSION_KEY':'name_tvk',
    'TAXON_NAME':'name','TAXON_AUTHORITY':'authority','RANK':'rank','NAME_STATUS':'name_status','NAME_TYPE':'name_type','DEPRECATED_DATE':'deprecated_date'})
sy=sy[['recommended_tvk','recommended_name','name_tvk','name','authority','is_recommended_name','rank','name_status','name_type','deprecated_date']].sort_values(['recommended_name','is_recommended_name','name'],ascending=[True,False,True])

# =====================================================================
# WRITE WORKBOOK
# =====================================================================
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter as CL
SHEETS=[('1_Freshbase_species',s1),('2a_RICT_species_unique',s2a),('2a_RICT_species_by_unit',s2a_long),('2b_RICT_taxa_as_reported',s2b),
        ('3_Morpho_taxa_as_reported',s3u),('3_Morpho_species',s3s)]+([('4_EA_units_as_scored',s4u),('4_EA_species',s4s)] if s4u is not None else [])+[('Linkage_UKSI',lk),('UKSI_synonyms',sy)]
CATS=list(CAT.values())+['Not in gap analysis (not a species/microspecies in UKSI, or redundant)']
README=[
 ('UKCEH DNA macroinvertebrates - COI barcode gap analysis',''),
 ('Built',pd.Timestamp.now().strftime('%Y-%m-%d')),
 ('UKSI',DB),('Gap analysis',args.gap),('RICT',args.rict),('Morphology',args.morpho),('EA identification levels',args.ea or 'not supplied'),('Script','mind-the-gap/macroinvert_processing/macroinvert_gap_analysis.py'),
 ('',''),('KEYS',''),
 ('taxon_version_key','UKSI recommended TVK - the join key across every sheet. organism_key also given.'),
 ('uksi_recommended_tvk','For RICT/Morpho taxa: the recommended UKSI TVK the source taxon maps to (several, ; separated, for composites).'),
 ('member_tvks','Extra UKSI taxa used to assess a unit reported as one taxon: aggregate members (e.g. Gammarus pulex/fossarum agg.), composite components (e.g. Dytiscidae incl. Noteridae), and members recovered from Catalogue of Life where the UKSI taxon is redundant with no current children.'),
 ('',''),('GAP CATEGORIES (from species_status in the gap file)',''),
]+[(v,k) for k,v in CAT.items()]+[
 ('bags_grade / issues','Kept as in the gap file (BAGS A-F; issues e.g. split_bins, shared_bin_interim, synonym_records).'),
 ('synonyms / other_names','From the gap file. uksi_synonyms = all non-recommended Latin names in UKSI for that TVK (full list with name TVKs in UKSI_synonyms).'),
 ('',''),('SHEETS',''),
 ('1_Freshbase_species','All 4,200 species flagged freshbase=Y in the gap file, plus freshbase taxa not in the gap file (aggregates, subspecies etc.). TLn_within_reported_taxon = species falls inside a RICT taxon at that level; TLn_reported_as_species = RICT records it at species level (incl. aggregate members).'),
 ('2a_RICT_species_unique','One row per UKSI species contained in any RICT taxon (TL1-5), with in_TLn flags.'),
 ('2a_RICT_species_by_unit','Long form: every RICT taxon x contained species.'),
 ('2b_RICT_taxa_as_reported','One row per RICT taxon per TL, assessed at the level reported. Covered = at least one barcoded (species_status != no_records) freshwater UKSI species within it. Counts per gap category and lists of missing / interim-BIN / barcoded species.'),
 ('3_Morpho_taxa_as_reported','As 2b, for each taxon in Morpho_data.tsv.'),
 ('3_Morpho_species','Unique UKSI species contained in the morphological taxa.'),
 ('4_EA_units_as_scored','One row per unit per EA scheme (BAU, WHPT, LIFE) at the level that scheme identifies it: species rows where BAU scores a family to species; family/class/phylum units otherwise; BAU Pisidium s.l. (genus group), crane-fly family group plus species of the seven named genera, and Chironomidae split into Tanypodinae, Diamesinae, Prodiamesinae, Orthocladiinae, Chironomini, Tanytarsini and other subfamilies. Coverage columns as 2b.'),
 ('4_EA_species','Unique UKSI freshwater species within the EA list, with the BAU/WHPT/LIFE unit each falls in, in_BAU/in_WHPT/in_LIFE flags and chironomid subfamily/tribe (from Catalogue of Life).'),
 ('Linkage_UKSI','Source code/name -> UKSI mapping with method and notes, for RICT, Morpho and the EA list.'),
 ('UKSI_synonyms','All Latin UKSI names (recommended and synonyms) for every TVK used in this workbook.'),
 ('',''),('METHOD NOTES',''),
 ('Descendant species','Taken from the UKSI lineage. Restricted to freshwater taxa: freshbase OR UKSI freshwater flag OR UKCEH freshwater list (any one). A species reported directly is always kept.'),
 ('RICT NBN codes','Used when the UKSI name for the code agrees with the RICT name. 74 NBNSYS0100... codes are UKSI TVKs of unrelated organisms (e.g. Lymnaeidae -> a moth); these and the 65 <NEW-CODE> taxa were resolved by name. See match_method / match_note.'),
 ('Groups / composites','Reported as a single unit. "X group" with no UKSI equivalent is mapped to the nominal taxon X (flagged). "(incl. ...)" composites are split into their component families for coverage.'),
 ('Redundant UKSI taxa','UKSI flags some names redundant with no current children (chironomid subfamilies/tribes, crane fly subgenera, Ancylidae, Naididae s.str., Hydracarina). Member genera/species came from Catalogue of Life (ChecklistBank 3LR) matched back to UKSI, or a manual mapping: Hydracarina -> Hydrachnidiae; RICT Pyralidae -> Acentropinae. Nominotypical subgenera, e.g. Limnophila (Limnophila), resolve to the whole genus.'),
 ('EA list (analysis 4)','Families in EA (traditional) sense: Hydrobiidae includes Tateidae (Potamopyrgus); Astacidae includes non-native crayfish (Cambaridae); Ancylidae = Ancylus group (Ancylus, Ferrissia) and is excluded from Planorbidae. Duplicate rows (second Pleidae) dropped; "Ecnomidaea" read as Ecnomidae. LIFE-only additions from RICT WFD72C App. II: Margaritiferidae, Mysidae, Talitridae, Chirocephalidae, Triopsidae and Argyroneta aquatica ("Agelinidae" = Agelenidae). Chironomid species placed in subfamily/tribe from the Catalogue of Life classification of their genus; Chironominae outside Chironomini/Tanytarsini stays at subfamily. Five genera that COL lists without a subfamily were placed manually: Virgatanytarsus and Stempellina (Tanytarsini), Diplocladius and Hydrosmittia (Orthocladiinae), Schineriella (Tanypodinae).'),
 ('Not assessable','Some taxa have no UKSI species in the gap file (covered = "No UKSI species in gap file"): several oligochaetes flagged redundant in UKSI, Aeolosoma/Aeolosomatidae, Simulium species complexes (UKSI Species group with no linked species) and families with no freshwater-flagged species. These need a direct BOLD check.'),
]

n_conf=ru.loc[ru.match_note.str.contains('unrelated taxon',na=False),'NBN_Code'].nunique(); n_new=ru.loc[ru.NBN_Code.str.startswith('<NEW'),'NBN_Code'].nunique()
README=[(a,b.replace('74 NBNSYS0100... codes',f'{n_conf} NBN codes').replace('the 65 <NEW-CODE>',f'the {n_new} <NEW-CODE>')) for a,b in README]
HF=PatternFill('solid',fgColor='1F4E78'); HFont=Font(name='Arial',bold=True,color='FFFFFF',size=10)
with pd.ExcelWriter(OUT,engine='openpyxl') as w:
    pd.DataFrame(README,columns=['Item','Description']).to_excel(w,sheet_name='README',index=False)
    pd.DataFrame().to_excel(w,sheet_name='Summary',index=False)
    for n,d in SHEETS: d.to_excel(w,sheet_name=n,index=False)
    wb=w.book
    wb._named_styles['Normal'].font=Font(name='Arial',size=10)
    hdr={}
    for n,d in SHEETS:
        ws=wb[n]; hdr[n]={c:CL(i+1) for i,c in enumerate(d.columns)}
        for c in ws[1]: c.fill=HF; c.font=HFont; c.alignment=Alignment(wrap_text=True,vertical='top')
        ws.freeze_panes='B2' if n!='UKSI_synonyms' else 'A2'; ws.auto_filter.ref=ws.dimensions
        for i,c in enumerate(d.columns):
            L=max([len(str(c))]+[len(str(x)) for x in d[c].head(300).fillna('')])
            ws.column_dimensions[CL(i+1)].width=min(max(10,L+2),50)
    ws=wb['README']; ws.column_dimensions['A'].width=45; ws.column_dimensions['B'].width=140
    for c in ws[1]: c.fill=HF; c.font=HFont
    for row in ws.iter_rows(min_row=2):
        row[1].alignment=Alignment(wrap_text=True,vertical='top')
        if row[0].value and not row[1].value: row[0].font=Font(name='Arial',bold=True,size=11)
    # ---- Summary with live formulas ----
    ws=wb['Summary']; B=Font(name='Arial',bold=True,size=11); r=1
    def q(s): return "'"+s+"'!"
    def hdr_row(vals):
        global r
        for i,v in enumerate(vals): c=ws.cell(r,i+1,v); c.fill=HF; c.font=HFont
        r+=1
    ws.cell(r,1,'COI gap summary - all counts are formulas over the analysis sheets').font=Font(name='Arial',bold=True,size=13); r+=2
    s='1_Freshbase_species'; cc=q(s)+'$'+hdr[s]['gap_category']+':$'+hdr[s]['gap_category']
    ws.cell(r,1,'Analysis 1 - Freshbase species by gap category').font=B; r+=1; hdr_row(['Gap category','Species']); a0=r
    for cat in CATS: ws.cell(r,1,cat); ws.cell(r,2,f'=COUNTIF({cc},A{r})'); r+=1
    ws.cell(r,1,'Total').font=B; ws.cell(r,2,f'=SUM(B{a0}:B{r-1})').font=B; r+=2
    s='2a_RICT_species_unique'; cc=q(s)+'$'+hdr[s]['gap_category']+':$'+hdr[s]['gap_category']
    ws.cell(r,1,'Analysis 2a - UKSI freshwater species within RICT taxa, by level').font=B; r+=1; hdr_row(['Gap category','Any TL']+TLS); a0=r
    for cat in CATS[:-1]:
        ws.cell(r,1,cat); ws.cell(r,2,f'=COUNTIF({cc},$A{r})')
        for i,t in enumerate(TLS):
            tc=q(s)+'$'+hdr[s]['in_'+t]+':$'+hdr[s]['in_'+t]
            ws.cell(r,3+i,f'=COUNTIFS({cc},$A{r},{tc},"Y")')
        r+=1
    ws.cell(r,1,'Total').font=B
    for i in range(6): ws.cell(r,2+i,f'=SUM({CL(2+i)}{a0}:{CL(2+i)}{r-1})').font=B
    r+=2
    for title,s,key in [('Analysis 2b - RICT taxa as reported: covered = any barcoded freshwater descendant','2b_RICT_taxa_as_reported','TL'),
                        ('Analysis 3 - Morphological taxa as reported','3_Morpho_taxa_as_reported',None)]:
        ws.cell(r,1,title).font=B; r+=1
        cov=q(s)+'$'+hdr[s]['covered_any_barcoded_descendant']+':$'+hdr[s]['covered_any_barcoded_descendant']
        cols=TLS if key else ['All taxa']
        hdr_row(['Outcome']+cols)
        tl=q(s)+'$'+hdr[s][key]+':$'+hdr[s][key] if key else None
        for lab,crit in [('Taxa (total)',None),('Covered (Y)','Y'),('Not covered (N)','N'),('No UKSI species in gap file','No UKSI species in gap file')]:
            ws.cell(r,1,lab)
            for i,t in enumerate(cols):
                if key: f=f'=COUNTIF({tl},"{t}")' if crit is None else f'=COUNTIFS({tl},"{t}",{cov},"{crit}")'
                else:
                    nm=q(s)+'$A:$A'; f=f'=COUNTA({nm})-1' if crit is None else f'=COUNTIF({cov},"{crit}")'
                ws.cell(r,2+i,f)
            r+=1
        r+=1
    s='3_Morpho_species'; cc=q(s)+'$'+hdr[s]['gap_category']+':$'+hdr[s]['gap_category']
    ws.cell(r,1,'Analysis 3 - UKSI freshwater species within morphological taxa').font=B; r+=1; hdr_row(['Gap category','Species']); a0=r
    for cat in CATS[:-1]: ws.cell(r,1,cat); ws.cell(r,2,f'=COUNTIF({cc},A{r})'); r+=1
    ws.cell(r,1,'Total').font=B; ws.cell(r,2,f'=SUM(B{a0}:B{r-1})').font=B; r+=2
    if s4u is not None:
        s='4_EA_units_as_scored'; cov=q(s)+'$'+hdr[s]['covered_any_barcoded_descendant']+':$'+hdr[s]['covered_any_barcoded_descendant']
        scc=q(s)+'$'+hdr[s]['scheme']+':$'+hdr[s]['scheme']
        ws.cell(r,1,'Analysis 4 - EA units at the level each scheme identifies them').font=B; r+=1; hdr_row(['Outcome']+SCHEMES)
        for lab,crit in [('Units (total)',None),('Covered (Y)','Y'),('Not covered (N)','N'),('No UKSI species in gap file','No UKSI species in gap file')]:
            ws.cell(r,1,lab)
            for i,t in enumerate(SCHEMES): ws.cell(r,2+i,f'=COUNTIF({scc},"{t}")' if crit is None else f'=COUNTIFS({scc},"{t}",{cov},"{crit}")')
            r+=1
        r+=1
        s='4_EA_species'; cc=q(s)+'$'+hdr[s]['gap_category']+':$'+hdr[s]['gap_category']
        ws.cell(r,1,'Analysis 4 - UKSI freshwater species within EA taxa, by scheme').font=B; r+=1; hdr_row(['Gap category','Any scheme']+SCHEMES); a0=r
        for cat in CATS[:-1]:
            ws.cell(r,1,cat); ws.cell(r,2,f'=COUNTIF({cc},$A{r})')
            for i,t in enumerate(SCHEMES):
                tc=q(s)+'$'+hdr[s]['in_'+t]+':$'+hdr[s]['in_'+t]; ws.cell(r,3+i,f'=COUNTIFS({cc},$A{r},{tc},"Y")')
            r+=1
        ws.cell(r,1,'Total').font=B
        for i in range(4): ws.cell(r,2+i,f'=SUM({CL(2+i)}{a0}:{CL(2+i)}{r-1})').font=B
    ws.column_dimensions['A'].width=60
    for i in range(2,8): ws.column_dimensions[CL(i)].width=12
print('WROTE',OUT)
for n,d in SHEETS: print(n,d.shape)
print(s2b.groupby('TL').covered_any_barcoded_descendant.value_counts().unstack(fill_value=0))
print(s3u.covered_any_barcoded_descendant.value_counts())
print(s1.gap_category.value_counts()); print(s2a.gap_category.value_counts()); print(s3s.gap_category.value_counts())
if s4u is not None:
    print(s4u.groupby('scheme').covered_any_barcoded_descendant.value_counts().unstack(fill_value=0))
    for sc in SCHEMES: print(sc, s4s[s4s['in_'+sc].eq('Y')].gap_category.value_counts().to_dict())
