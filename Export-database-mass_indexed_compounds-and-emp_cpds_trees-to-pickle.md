## Export to pickle

```
>>> from jms.dbStructures import *
>>> KCD = knownCompoundDatabase()
>>> list_compounds = json.load(open('list_compounds_HMDB4.json'))
>>> KCD.mass_index_list_compounds(list_compounds)
>>> KCD.build_emp_cpds_index()
>>> 
>>> import pickle
>>> with open('mass_indexed_compounds.pickle', 'wb') as f:
...   pickle.dump(KCD.mass_indexed_compounds, f, pickle.HIGHEST_PROTOCOL)
... 
>>> with open('emp_cpds_trees.pickle', 'wb') as f:
...   pickle.dump(KCD.emp_cpds_trees, f, pickle.HIGHEST_PROTOCOL)

```

## Read back
```
>>> mass_indexed_compounds = pickle.load( open('mass_indexed_compounds.pickle', 'rb') )
>>> emp_cpds_trees = pickle.load( open('emp_cpds_trees.pickle', 'rb') )
>>> emp_cpds_trees.keys()
dict_keys(['pos', 'neg'])
>>> emp_cpds_trees['pos'][21301]
[{'mz': 213.018721834, 'parent_epd_id': 'C9H8ClNO3_213.019271', 'ion_relation': 'M[1+]'}, {'mz': 213.01588514677002, 'parent_epd_id': 'C10H6O4_190.026609', 'ion_relation': 'M+Na[1+]'}]
```