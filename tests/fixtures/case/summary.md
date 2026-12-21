<!-- summary:start -->
## Summary (local model, verified)

Written by the local model qwen2.5:7b-instruct at <endpoint> from the facts of this report. The verifier kept 2 sentences and dropped 2; the record beside the report holds the prompt, the response and each dropped sentence with its reason. Each sentence cites facts by ID. The verifier checks the IDs, PMIDs, numbers, genes and variants a sentence names against the facts it cites; it does not check the wording.

- The variant chr1:1000:A:G has no gnomAD record at a covered site. [E14]
- ClinVar lists the variant as Pathogenic with 2 stars. [E16]

| ID | fact |
|---|---|
| E14 | chr1:1000:A:G POP\_GNOMAD not\_met; reason: no gnomAD record at a covered site; source gnomad\_af v4.1 |
| E16 | chr1:1000:A:G CLINVAR met; clinvar\_id=VCV1, clin\_sig=Pathogenic, review\_status=criteria\_provided,\_multiple\_submitters,\_no\_conflicts, stars=2, conflict=false, mc=SO:0001583\|missense\_variant; reason: Pathogenic, 2 star(s); source clinvar\_variants 2026-12-07 |
