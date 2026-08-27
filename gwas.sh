plink --vcf ./final.vcf.gz --out final --allow-extra-chr  --make-bed
awk '{print$1}' final.fam |while read line; do grep ${line} ./pheno_all.txt ; done | awk -v OFS="\t" '{print$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,$13,$14}' > p.txt
awk -v OFS="\t" '{print$1,$2,$3,$4,$5}' final.fam | paste - p.txt > temp 
mv temp final.fam
gemma -bfile ./final -gk 1 -o final.kinship
gemma -bfile ./final -k ./final.kinship.cXX.txt -lmm 1 -o pheno1.lmm -n 1