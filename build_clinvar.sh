rm -v variant_summary.txt
rm -v clinvar.vcf clinvar.vcf.gz clinvar.vcf.gz.tbi

echo "Downloading Variant Summary"
curl https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz | \
zcat | \
grep "GRCh38" | \
cut -f1,4,5,7-9,16,17,25-27,31 > variant_summary.txt

echo "Downloading Clinvar.vcf.gz"
axel https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
axel https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi

python3 process_clinvar.py