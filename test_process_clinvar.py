import gzip
import tempfile
import unittest
from pathlib import Path

from process_clinvar import prefix_chr, process_vcf


class ChromosomePrefixTests(unittest.TestCase):
    def test_prefixes_unprefixed_chromosomes(self) -> None:
        self.assertEqual(prefix_chr("1"), "chr1")
        self.assertEqual(prefix_chr("MT"), "chrMT")

    def test_does_not_duplicate_existing_prefix(self) -> None:
        self.assertEqual(prefix_chr("chr1"), "chr1")
        self.assertEqual(prefix_chr("CHR2"), "CHR2")

    def test_process_vcf_updates_record_chromosomes(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            input_path = Path(directory) / "input.vcf.gz"
            output_path = Path(directory) / "output.vcf"

            with gzip.open(input_path, "wt", encoding="utf-8") as source:
                source.write(
                    "##fileformat=VCFv4.2\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "1\t123\t.\tA\tG\t.\tPASS\tCLNSIG=Pathogenic\n"
                    "chr2\t456\t.\tC\tT\t.\tPASS\t.\n"
                )

            process_vcf(input_path, output_path, {})

            records = [
                line
                for line in output_path.read_text(encoding="utf-8").splitlines()
                if line and not line.startswith("#")
            ]
            self.assertEqual(records[0].split("\t")[0], "chr1")
            self.assertEqual(records[1].split("\t")[0], "chr2")


if __name__ == "__main__":
    unittest.main()
