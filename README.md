# mutatex
Scripts and facilities for in-silico mutagenesis with FoldX.

Cancer Structural Biology Group, Danish Cancer Society Research Center, Strandboulevarden 49, 2100, Copenhagen, Denmark
Cancer Systems Biology, Section of Bioinformatics, Department of Health and Technology, Technical University of Denmark, 2800, Lyngby, Copenhagen

Repository associated to the publication:


MutateX: an automated pipeline for in-silico saturation mutagenesis of protein structures and structural ensembles
Matteo Tiberti*, Thilde Terkelsen, Kristine Degn, Ludovica Beltrame, Tycho Canter Cremers, Isabelle da Piedade,   Miriam Di Marco, Emiliano Maiani, Elena Papaleo*,  Brief Bioinform. 2022 Mar 22;bbac074. doi: 10.1093/bib/bbac074


corresponding authors: Elena Papaleo, elpap-at-dtu.dk, elenap-at-cancer.dk; Matteo Tiberti: tiberti-at-cancer.dk

PLEASE, CITE THE PUBLICATION ABOVE IF YOU USE THE SCRIPTS FOR YOUR OWN RESEARCH
AND LEAVE US COMMENTS IN THE ISSUES PAGE OF THIS REPOSITORY, WE WOULD LOVE YOUR FEEDBACK

Please refer to INSTALL file for installation instructions, and to the manual
for in-depth documentation. All scripts can be run with the -h flags which
prints a comprehensive help message

## Exporting individual FoldX repeats

Use `ddg2replicates` to export stability DDGs from a MutateX
`mutations.tar.gz` archive. Put one chain-aware FoldX mutation per line in
`selected.txt`, for example `AA56G` for Ala56 to Gly in chain A. Use a
comma-separated line for a simultaneous mutation across chains. For a coupled
oligomer scan, list the mutation for every chain in that group on the same line.

```bash
ddg2replicates mutations.tar.gz -L selected.txt -o repeats.tsv
```

The TSV contains the mutation, structural model, original 0-based FoldX repeat
index (0–4 for five runs), and stability DDG in kcal/mol. Stability is the
default. The archive must retain `Dif_*.fxout` and either
`individual_list.txt` or the mutation order in `MutateFoldXRun.log`.

To export binding DDGs, run the scan with `mutatex -B` (or `--binding-energy`)
and use `-I` to supply the interface runfile template. Then run the exporter:

```bash
ddg2replicates mutations.tar.gz -L selected.txt --energy binding -o binding-repeats.tsv
```

Binding mode pairs the mutant and wild-type FoldX `Summary_*_AC.fxout` files
and subtracts the wild-type interaction energy for each matched interface.
Binding DDGs are rounded to six decimal places. The TSV includes an
`interface` column, such as `A-B`, and reports every chain pair in the FoldX
summaries for each repeat, including pairs without a mutated chain. Missing
or ambiguous pairs produce an error.
