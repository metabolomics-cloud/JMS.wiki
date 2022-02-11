# HMDB data handling

for parsing, see `jms.utils.hmdb`.

## Produce desired compound JSON

- Yet to get properties like logP

```
>>> from parse_hmdb4 import * 
>>> 
>>> import os
>>> files = [f for f in os.listdir('.') if '.xml' in f]
>>> files
['HMDB4_part2.xml', 'HMDB4_part3.xml', 'HMDB4_part1.xml', 'HMDB4_part4.xml', 'HMDB4_part5.xml']
>>> myResults = []  
>>> wanted = ['accession', 'name', 'chemical_formula', 'monisotopic_molecular_weight', 'smiles', 'inchikey', 'pubchem_compound_id', 'kegg_id', 'chebi_id',]
>>> 
>>> for f in files:
...   myResults += parse_a_file(f, wanted)
... 
Found 17478 entries.
Found 21801 entries.
Found 22506 entries.
Found 21667 entries.
Found 30770 entries.
>>> myResults[0]
{'accession': 'HMDB0042003', 'name': 'Pyronaridine', 'chemical_formula': 'C29H32ClN5O2', 'monisotopic_molecular_weight': '517.224453', 'smiles': 'COC1=CC=C2NC3=C(C=CC(Cl)=C3)C(N=C3C=C(CN4CCCC4)C(=O)C(CN4CCCC4)=C3)=C2N1', 'inchikey': 'YFYLPWJKCSESGB-UHFFFAOYSA-N', 'pubchem_compound_id': '5485198', 'kegg_id': '', 'chebi_id': ''}
>>> 
>>> 
>>> new = []
>>> for R in myResults:
...   if R['monisotopic_molecular_weight']:
...     new.append( {'primary_id': R['accession'], 'primary_db': 'HMDB', 'name': R['name'], 'neutral_formula': R['chemical_formula'], 'neutral_formula_mass': float(R['monisotopic_molecular_weight']), 'SMILES': R['smiles'], 'inchikey': R['inchikey'], 'other_ids': {'PubChem': R['pubchem_compound_id'], 'KEGG': R['kegg_id'], 'ChEBI': R['chebi_id'],}} )
... 
>>> len(new)
114202
>>> len(myResults)
114222
>>> 
>>> new[445]
{'primary_id': 'HMDB0042472', 'primary_db': 'HMDB', 'name': 'TG(14:0/22:1(13Z)/22:4(7Z,10Z,13Z,16Z))', 'neutral_formula': 'C61H108O6', 'neutral_formula_mass': 936.814591198, 'SMILES': '[H][C@](COC(=O)CCCCCCCCCCCCC)(COC(=O)CCCCC\\C=C/C\\C=C/C\\C=C/C\\C=C/CCCCC)OC(=O)CCCCCCCCCCC\\C=C/CCCCCCCC', 'inchikey': 'NDYSJNXSSRKHCQ-LHDKJNFNSA-N', 'other_ids': {'PubChem': '131753609', 'KEGG': '', 'ChEBI': ''}}
>>> 
>>> import json
>>> 
>>> with open('list_compounds_HMDB4.json', 'w', encoding='utf-8') as f:
...   json.dump(new, f, ensure_ascii=False, indent=2)
... 

```


## Old script getting short format
```
shuzhao@red5:~$ ipython3
Python 3.8.10 (default, Jun  2 2021, 10:49:15) 
Type 'copyright', 'credits' or 'license' for more information
IPython 7.13.0 -- An enhanced Interactive Python. Type '?' for help.

In [2]: mydir = '/home/shuzhao/li.github/mass2chem/mass2chem/identifiers/'                                                

In [3]:                                                                                                                   

In [3]: hmdb = mydir + 'HMDB4_compounds.tsv'                                                                              

In [4]: refmet = mydir + 'refmet.csv'                                                                                     

In [5]:                                                                                                                   

In [5]: refmet = open(refmet).readlines()                                                                                 

In [6]: len(refmet)                                                                                                       
Out[6]: 95386


In [8]: refmet[0]                                                                                                         
Out[8]: ' refmet_name,super_class,main_class,sub_class,formula,exactmass,inchi_key,pubchem_cid\n'


In [11]: refmet[-5:]                                                                                                      
Out[11]: 
['"Sitosterol","Sterol Lipids","Sterols","Stigmasterols",C29H50O,414.3862,KZJWDPNRJALLNS-VJSFXXLFSA-N,222284\n',
 '"Stigmasta-7,22E,25-trien-3beta-ol","Sterol Lipids","Sterols","Stigmasterols",C29H46O,410.3549,IMWBKGMKWXIXEQ-FXIAWGAOSA-N,5283656\n',
 '"Stigmasterol","Sterol Lipids","Sterols","Stigmasterols",C29H48O,412.3705,HCXVJBMSMIARIN-PHZDYDNGSA-N,5280794\n',
 '"Taccalonolide A","Sterol Lipids","Sterols","Withanolides",C36H46O14,702.2888,PTTJLTMUKRRHAT-VJAKQJMOSA-N,441685\n',
 '\n']

In [13]: refmet_formulae = []                                                                                             

In [14]: for x in refmet: 
    ...:     try: 
    ...:         refmet_formulae.append(x.split(',')[4]) 
    ...:     except IndexError: 
    ...:         print(x) 
    ...:                                                                                                                  



In [15]: len(refmet_formulae)                                                                                             
Out[15]: 95385

In [16]: len(set(refmet_formulae))                                                                                        
Out[16]: 14007

In [17]:                                                                                                                  

In [17]:                                                                                                                  

In [17]: # check overlap Pubchem IDs                                                                                      

In [18]: refmet = [x for x in refmet if x.strip()]                                                                        

In [19]: len(refmet)                                                                                                      
Out[19]: 95385

In [20]: refmet[0]split(',')[7]                                                                                           
  File "<ipython-input-20-b7e83dc393f7>", line 1
    refmet[0]split(',')[7]
             ^
SyntaxError: invalid syntax


In [21]: refmet[0].split(',')[7]                                                                                          
Out[21]: 'pubchem_cid\n'

In [22]:                                                                                                                  

In [22]: rds = [x.split(',')[7].strip() for x in refmet]                                                                  

In [23]: hmdb = open(hmdb).readlines()                                                                                    

In [24]: len(hmdb)                                                                                                        
Out[24]: 114223

In [25]: hmdb[-3:]                                                                                                        
Out[25]: 
['HMDB0104050\tTG(i-16:0/a-15:0/i-14:0)[rac]\tC48H92O6\t764.689390682\t\t131812187\n',
 'HMDB0104051\tTG(16:0/a-15:0/14:0)[rac]\tC48H92O6\t764.689390682\t\t131812188\n',
 'HMDB0104052\tTG(i-16:0/a-15:0/14:0)[rac]\tC48H92O6\t764.689390682\t\t131812189\n']

In [26]: hmdb[0].split('\t')                                                                                              
Out[26]: 
['accession',
 'name',
 'chemical_formula',
 'monisotopic_molecular_weight',
 'kegg_id',
 'pubchem_compound_id\n']

In [27]: hmdb[0].split('\t')[5].strip()                                                                                   
Out[27]: 'pubchem_compound_id'

In [28]:                                                                                                                  

In [28]: hds = [x.split('\t')[5].strip() for x in hmdb]                                                                   

In [29]: len(hds), len(rds)                                                                                               
Out[29]: (114223, 95385)

In [31]: overlap = set(hds).intersection( set(rds) )                                                                      

In [32]:                                                                                                                  

In [32]: len(overlap)                                                                                                     
Out[32]: 3309

In [33]:                                                                                                                  

In [33]: len(set(hds))                                                                                                    
Out[33]: 99245

In [34]: len(set(rds))                                                                                                    
Out[34]: 23028

In [35]:                                                                                                                  

In [35]: len(hmdb), len(refmet)                                                                                           
Out[35]: (114223, 95385)

In [36]:                                                                                                                  

In [36]: serum = open('/home/shuzhao/projects/resources/HMDB-4.0/parsed_serum_metabolites.tsv').readlines()               

In [37]:                                                                                                                  

In [37]: h0 = [x.split('\t')[0] for x in hmdb[1:]]                                                                        

In [38]: h2 = [x.split('\t')[0] for x in serum[1:]]                                                                       

In [39]:                                                                                                                  

In [39]: len(h0), len(h2)                                                                                                 
Out[39]: (114222, 25411)

In [40]: len(set(h0).intersection(set(h2)))                                                                               
Out[40]: 25411

In [41]: len(h0) - len(h2)                                                                                                
Out[41]: 88811

In [42]:                                                                                                                  

In [42]:                                                                                                                  

In [42]: # do formula - monomass - cpds dict                                                                              

In [43]:                                                                                                                  

In [43]: t = 764.689390682                                                                                                


In [45]: import numpy as np                                                                                               


In [47]: np.round(t, 6)                                                                                                   
Out[47]: 764.689391

In [48]: round(t, 6)                                                                                                      
Out[48]: 764.689391

In [49]:                                                                                                                  

In [49]: dict_serum , dict_hmdb_others = {}, {}                                                                           

In [50]: dict_hmdb_serum , dict_hmdb_others = {}, {}                                                                      

In [51]:                                                                                                                  

In [51]: len(hmdb)                                                                                                        
Out[51]: 114223

In [52]: hmdb[0]                                                                                                          
Out[52]: 'accession\tname\tchemical_formula\tmonisotopic_molecular_weight\tkegg_id\tpubchem_compound_id\n'

In [53]:                                                                                                                  

In [53]: h2[:3]                                                                                                           
Out[53]: ['HMDB0000001', 'HMDB0000002', 'HMDB0000005']

In [54]: hdict = {}                                                                                                       

In [55]: for line in hmdb[1:]: 
    ...:     a = line.split('\t') 
    ...:     hdict[a[0]] = a 
    ...:                                                                                                                  

In [56]: len(hmdb), len(hdict)                                                                                            
Out[56]: (114223, 114222)

In [58]: a                                                                                                                
Out[58]: 
['HMDB0000580',
 'Chondroitin sulfate',
 '(C14H21NO17S2)nH2O',
 '',
 'C00607',
 '\n']

In [59]: dict_hmdb_serum , dict_hmdb_others = {}, {}                                                                      

In [60]: hdict = {}                                                                                                       

In [61]: for line in hmdb[1:]: 
    ...:     a = line.split('\t') 
    ...:     if a[3].strip(): 
    ...:         hdict[a[0]] = a 
    ...:                                                                                                                  

In [62]: len(hdict)                                                                                                       
Out[62]: 114202

In [65]: len(dict_hmdb_serum)                                                                                             
Out[65]: 239

In [66]: dict_hmdb_serum , dict_hmdb_others = {}, {}                                                                      

In [69]: for x in h2:  
    ...:     try: 
    ...:         a = hdict[x]  
    ...:         k = a[2]+ '_' + str(round(float(a[3]),6))  
    ...:         if k in dict_hmdb_serum:  
    ...:             dict_hmdb_serum[k].append( a[:2] )  
    ...:         else:  
    ...:             dict_hmdb_serum[k] = [a[:2]]  
    ...:     except KeyError: 
    ...:         print(x) 
    ...:                                                                                                                  
HMDB0000580
HMDB0001304
HMDB0001394
HMDB0002061

In [70]:                                                                                                                  

In [70]: len(dict_hmdb_serum)                                                                                             
Out[70]: 3132


In [72]: list(dict_hmdb_serum.items())[:3]                                                                                
Out[72]: 
[('C7H11N3O2_169.085127',
  [['HMDB0000001', '1-Methylhistidine'],
   ['HMDB0000479', '3-Methylhistidine']]),
 ('C3H10N2_74.084398',
  [['HMDB0000002', '1,3-Diaminopropane'],
   ['HMDB0013136', '1,2 Diaminopropane']]),
 ('C4H6O3_102.031694',
  [['HMDB0000005', '2-Ketobutyric acid'],
   ['HMDB0000060', 'Acetoacetic acid']])]

In [73]:                                                                                                                  

In [73]: massDict_hmdb_serum , massDict_hmdb = {}, {}                                                                     

In [74]: massDict_hmdb_serum = dict_hmdb_serum                                                                            

In [75]:                                                                                                                  

In [75]: str(list(dict_hmdb_serum.items())[:3])                                                                           
Out[75]: "[('C7H11N3O2_169.085127', [['HMDB0000001', '1-Methylhistidine'], ['HMDB0000479', '3-Methylhistidine']]), ('C3H10N2_74.084398', [['HMDB0000002', '1,3-Diaminopropane'], ['HMDB0013136', '1,2 Diaminopropane']]), ('C4H6O3_102.031694', [['HMDB0000005', '2-Ketobutyric acid'], ['HMDB0000060', 'Acetoacetic acid']])]"

In [76]: list(hdict.items())[:3]                                                                                          
Out[76]: 
[('HMDB0104053',
  ['HMDB0104053',
   'TG(16:0/a-15:0/i-14:0)[rac]',
   'C48H92O6',
   '764.689390682',
   '',
   '131812190\n']),
 ('HMDB0104054',
  ['HMDB0104054',
   'TG(16:0/i-15:0/14:0)',
   'C48H92O6',
   '764.689390682',
   '',
   '\n']),
 ('HMDB0104055',
  ['HMDB0104055',
   'TG(i-16:0/15:0/i-14:0)',
   'C48H92O6',
   '764.689390682',
   '',
   '131812192\n'])]

In [77]: len(h0), len(h2)                                                                                                 
Out[77]: (114222, 25411)

In [78]: len(massDict_hmdb_serum)                                                                                         
Out[78]: 3132

In [79]: for x in h0:  
    ...:     try: 
    ...:         a = hdict[x]  
    ...:         k = a[2]+ '_' + str(round(float(a[3]),6))  
    ...:         if k in massDict_hmdb:  
    ...:             massDict_hmdb[k].append( a[:2] )  
    ...:         else:  
    ...:             massDict_hmdb[k] = [a[:2]]  
    ...:     except KeyError: 
    ...:         print(x) 
    ...:                                                                                                                  
HMDB0240290
HMDB0060453
HMDB0062462
HMDB0062745
HMDB0000580
HMDB0000629
HMDB0000632
HMDB0000652
HMDB0001304
HMDB0001394
HMDB0001513
HMDB0002061
HMDB0003403
HMDB0004162
HMDB0006353
HMDB0032198
HMDB0032263
HMDB0032337
HMDB0033369
HMDB0037138

In [80]:                                                                                                                  
In [83]: len(massDict_hmdb)                                                                                               
Out[83]: 11937

In [84]: len(massDict_hmdb_serum)                                                                                         
Out[84]: 3132

In [85]:                                                                                                                  

In [85]: w = open('massDicts.py', 'w')                                                                                    

In [86]: w.write('version="20210727, HMDB4, SL", \n')                                                                     
Out[86]: 32

In [87]: w.write('massDict_hmdb = ' + str(massDict_hmdb) + '\n')                                                          
Out[87]: 7042124

In [88]: w.write('massDict_hmdb_serum = ' + str(massDict_hmdb_serum) + '\n')                                              
Out[88]: 1445841

In [89]:                                                                                                                  

In [89]: w.close()                                                                                                        

In [90]:        

```