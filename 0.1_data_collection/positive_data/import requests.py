import requests
import pandas as pd
import re

url = "https://rest.uniprot.org/uniprotkb/stream"
params = {
    "query": "(reviewed:true) AND (taxonomy_id:2759) AND (fragment:false) "
             "AND (length:[40 TO *]) AND (existence:1) AND (ft_signal_exp:*)",
    "format": "tsv",
    "fields": "accession,organism_name,lineage,length,ft_signal,sequence",
}

r = requests.get(url, params=params, timeout=300)
r.raise_for_status()

with open("uniprot_results.tsv", "w", encoding="utf-8") as f:
    f.write(r.text)

df = pd.read_csv("uniprot_results.tsv", sep="\t")

# sp = regex pattern extracting the start (group 1) and end (group 2) of the signal peptide
sp = re.compile(r'^SIGNAL\s+(\d+)\.\.(\d+)\b', re.IGNORECASE)

def sp_ok(v):  # v = text of a single cell in the "Signal peptide" column
    if pd.isna(v):
        return False
    cell_into_text = str(v).strip().lower()
    if "not cleaved" in cell_into_text or "unknown" in cell_into_text or any(c in cell_into_text for c in "?<>"):
        return False
    m = sp.match(cell_into_text)  # m = regex match object on the cell
    return bool(m) and int(m.group(1)) == 1 and int(m.group(2)) >= 14 #group1 capture the the start position of the SP, group 2 the end position of it
    # in the end returns False/True based on respected filters for every row

col = df["Signal peptide"].apply(sp_ok)  # col = boolean series (True/False) for each row 

clean = df[col].copy()  # clean = dataset containing only valid positive entries
df[col == False].to_csv("positive_SP_excluded.tsv", sep="\t", index=False)

# Extract taxonomic kingdom and numeric cleavage position, then save TSV and FASTA
def kingdom(s):  # s = string containing the full taxonomic lineage of the row
    parts = [p.strip() for p in str(s).split(',')]
    names = {re.sub(r'\s*\(.*\)$', '', p) for p in parts}
    if 'Metazoa' in names:         return 'Metazoa'
    if 'Fungi' in names:           return 'Fungi'
    if 'Viridiplantae' in names:   return 'Plants'
    return 'Other'

def cleavage_site(s):  # s = already validated "Signal peptide" string
    m = sp.match(str(s).strip())
    return int(m.group(2)) if m else None #group2 corresponds to the end position of the SP, and therefore the CS position

out = pd.DataFrame({
    'accession':     clean['Entry'],
    'organism':      clean['Organism'],
    'kingdom':       clean['Taxonomic lineage'].apply(kingdom),
    'length':        clean['Length'].astype(int),
    'cleavage_site': clean['Signal peptide'].apply(cleavage_site),
    'sequence':      clean['Sequence']
})

out.to_csv('positive_data.tsv', sep='\t', index=False)

with open("positive_SP_clean.fasta", "w", encoding="utf-8") as f:
    for _, row in clean.iterrows():  
        f.write(f">{row['Entry']}\n{row['Sequence']}\n")
