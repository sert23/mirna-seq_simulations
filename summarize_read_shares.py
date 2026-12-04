import csv
from pathlib import Path
root=Path('./results')
with (root/'observed_sample_read_shares.tsv').open('w',newline='') as out:
 writer=csv.writer(out,delimiter='\t')
 writer.writerow(['dataset','sample','total_reads','selected_reads','selected_read_pct'])
 for folder in sorted(p.parent for p in root.rglob('COMPLETE')):
  with (folder/'membership_and_effects.tsv').open() as f:
   members={row['miRNA'] for row in csv.DictReader(f,delimiter='\t')}
  with (folder/'simulated_counts.tsv').open() as f:
   reader=csv.reader(f,delimiter='\t'); header=next(reader); totals=[0]*30; selected=[0]*30
   for row in reader:
    vals=[int(x) for x in row[1:]]
    totals=[a+b for a,b in zip(totals,vals)]
    if row[0] in members: selected=[a+b for a,b in zip(selected,vals)]
  for name,n,s in zip(header[1:],totals,selected):
   writer.writerow([str(folder.relative_to(root)),name,n,s,100*s/n])
