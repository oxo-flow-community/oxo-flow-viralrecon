"""Numeric fixture tests for the bundled Python scripts."""

import csv
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
IVAR_SCRIPT = REPO / "scripts" / "ivar_variants_to_vcf.py"
LONG_TABLE_SCRIPT = REPO / "scripts" / "make_variants_long_table.py"

IVAR_HEADER = [
    "REGION", "POS", "REF", "ALT", "REF_DP", "REF_RV", "REF_QUAL",
    "ALT_DP", "ALT_RV", "ALT_QUAL", "ALT_FREQ", "TOTAL_DP", "PVAL", "PASS",
    "GFF_FEATURE", "REF_CODON", "REF_AA", "ALT_CODON", "ALT_AA", "POS_AA",
]


def write_ivar_tsv(path, rows):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=IVAR_HEADER, delimiter="\t")
        writer.writeheader()
        for i, row in enumerate(rows):
            full = {
                "REGION": "custom_contig", "POS": str(100 + i), "REF": "A",
                "ALT": "T", "REF_DP": "60", "REF_RV": "30", "REF_QUAL": "35",
                "ALT_DP": "40", "ALT_RV": "20", "ALT_QUAL": "35",
                "ALT_FREQ": "0.40", "TOTAL_DP": "100", "PVAL": "0.01",
                "PASS": "TRUE", "GFF_FEATURE": "CDS", "REF_CODON": "AAA",
                "REF_AA": "K", "ALT_CODON": "ATA", "ALT_AA": "I", "POS_AA": "5",
            }
            full.update({k: str(v) for k, v in row.items()})
            writer.writerow(full)


def run_ivar(tsv, out, fasta, *extra):
    return subprocess.run(
        [sys.executable, str(IVAR_SCRIPT), str(tsv), str(out),
         "--fasta", str(fasta), "--ignore_strand_bias", *extra],
        capture_output=True, text=True, timeout=120,
    )


def parse_vcf(path):
    rows = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith("#"):
            continue
        field = line.split("\t")
        rows[int(field[1])] = field
    return rows


def load_long_table_module():
    spec = importlib.util.spec_from_file_location(
        "make_variants_long_table_under_test", LONG_TABLE_SCRIPT
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class IvarVariantsToVcfTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.fasta = self.dir / "custom.fa"
        self.fasta.write_text(">custom_contig\nACGTACGTAC\n")
        self.tsv = self.dir / "S1.tsv"
        write_ivar_tsv(self.tsv, [
            {"POS": "100", "PASS": "TRUE", "ALT_QUAL": "35", "ALT_FREQ": "0.40"},
            {"POS": "101", "PASS": "FALSE", "ALT_QUAL": "35", "ALT_FREQ": "0.50"},
            {"POS": "102", "PASS": "TRUE", "ALT_QUAL": "19", "ALT_FREQ": "0.45"},
            {"POS": "103", "PASS": "TRUE", "ALT_QUAL": "20", "ALT_FREQ": "0.45"},
            {"POS": "104", "PASS": "TRUE", "ALT_QUAL": "bad", "ALT_FREQ": "0.45"},
            {"POS": "105", "PASS": "TRUE", "ALT_QUAL": "NA", "ALT_FREQ": "0.45"},
        ])

    def tearDown(self):
        self.tmp.cleanup()

    def test_filters_are_numeric_and_non_numeric_qual_is_bq(self):
        out = self.dir / "S1.vcf"
        proc = run_ivar(self.tsv, out, self.fasta)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        rows = parse_vcf(out)
        self.assertEqual(rows[100][6], "PASS")
        self.assertEqual(rows[101][6], "ft")
        self.assertEqual(rows[102][6], "bq")
        self.assertEqual(rows[103][6], "PASS")  # threshold is >= 20
        self.assertEqual(rows[104][6], "bq")    # non-numeric -> bq, no crash
        self.assertEqual(rows[105][6], "bq")    # missing/NA -> bq
        self.assertIn("##contig=<ID=custom_contig,length=10>", out.read_text())
        self.assertNotIn("NC_045512.2", out.read_text())

    def test_pass_only_uses_boolean_mask(self):
        out = self.dir / "S1.pass.vcf"
        proc = run_ivar(self.tsv, out, self.fasta, "--pass_only")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        rows = parse_vcf(out)
        self.assertEqual(sorted(rows), [100, 102, 103, 104, 105])
        self.assertEqual(rows[101][6] if 101 in rows else None, None)
        self.assertEqual(rows[103][6], "PASS")
        self.assertEqual(rows[104][6], "bq")

    def test_allele_freq_threshold_numeric(self):
        out = self.dir / "S1.af.vcf"
        proc = run_ivar(self.tsv, out, self.fasta, "--allele_freq_threshold", "0.45")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        rows = parse_vcf(out)
        self.assertNotIn(100, rows)  # 0.40 < 0.45
        self.assertIn(101, rows)     # 0.50
        self.assertIn(102, rows)     # 0.45 boundary (>=)

    def test_merge_rule_check_numeric_intervals(self):
        spec = importlib.util.spec_from_file_location("ivar_under_test", IVAR_SCRIPT)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        ivar = module.IvarVariants(
            file_in=str(self.tsv), file_out=str(self.dir / "x.vcf"),
            pass_only=False, freq_threshold=0, bad_qual_threshold=20,
            merge_af_threshold=0.25, consensus_af=0.75,
            ignore_stbias=True, ignore_merge=False, fasta=str(self.fasta),
        )
        ivar.consensus_merge = False

        def adict(afs):
            return {i: {"AF": af, "set": "alt"} for i, af in enumerate(afs)}

        def check(afs):
            return ivar.merge_rule_check([adict(afs)])

        high = adict([0.8, 0.9])
        self.assertEqual(ivar.merge_rule_check([high]), [high])

        interval = adict([0.50, 0.55])
        self.assertEqual(ivar.merge_rule_check([interval]), [interval])

        # Old always-true `af > 0.4 or af < 0.6` returned the first dict for
        # every numeric AF; the fixed interval + distance logic rejects these.
        self.assertEqual(check([0.10, 0.80]), [])
        self.assertEqual(check([0.0, 0.5]), [])
        self.assertEqual(check([0.25, 0.75]), [])

        close = adict([0.25, 0.35])
        self.assertEqual(ivar.merge_rule_check([close]), [close])

        # 0.55 is in (0.4, 0.6) but 0.65 is not: falls through to distance
        # check (|0.65-0.55| = 0.10 < 0.25) and stays valid.
        mixed = adict([0.55, 0.65])
        self.assertEqual(ivar.merge_rule_check([mixed]), [mixed])


class MakeVariantsLongTableTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.mod = load_long_table_module()

    def tearDown(self):
        self.tmp.cleanup()

    def test_ivar_query_table_af_rounding(self):
        query = self.dir / "S1.bcftools_query.txt"
        query.write_text(
            "#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]REF_DP\t[8]ALT_DP\n"
            "custom_contig\t100\tA\tT\tPASS\t100\t60\t40\n"
            "custom_contig\t101\tC\tG\tPASS\t99\t65\t34\n"
            "custom_contig\t102\tG\tA\tPASS\t24\t8\t16\n"
        )
        table = self.mod.ivar_bcftools_query_to_table(str(query))
        self.assertEqual(list(table["AF"]), [0.4, 0.34, 0.67])
        self.assertEqual(list(table["DP"]), [100, 99, 24])
        self.assertEqual(list(table["ALT_DP"]), [40, 34, 16])

    def test_bcftools_ad_parsing_and_af_rounding(self):
        query = self.dir / "S1.bcftools_query.txt"
        query.write_text(
            "#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]AD\n"
            "custom_contig\t100\tA\tT\tPASS\t100\t0,40\n"
            "custom_contig\t101\tC\tG\tPASS\t99\t65,34\n"
        )
        table = self.mod.bcftools_bcftools_query_to_table(str(query))
        self.assertEqual(list(table["REF_DP"]), [0, 65])
        self.assertEqual(list(table["ALT_DP"]), [40, 34])
        self.assertEqual(list(table["AF"]), [0.4, 0.34])
        self.assertNotIn("AD", table.columns)

    def test_empty_query_table_is_empty(self):
        query = self.dir / "empty.bcftools_query.txt"
        query.write_text(
            "#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]REF_DP\t[8]ALT_DP\n"
        )
        table = self.mod.ivar_bcftools_query_to_table(str(query))
        self.assertTrue(table.empty)

    def test_main_merges_numeric_table(self):
        qdir = self.dir / "bcftools_query"
        sdir = self.dir / "snpsift"
        pdir = self.dir / "pangolin"
        qdir.mkdir(); sdir.mkdir(); pdir.mkdir()
        (qdir / "S1.bcftools_query.txt").write_text(
            "#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]REF_DP\t[8]ALT_DP\n"
            "custom_contig\t100\tA\tT\tPASS\t100\t60\t40\n"
        )
        (sdir / "S1.snpsift.txt").write_text(
            "CHROM\tPOS\tREF\tALT\tGENE\tEFFECT\tHGVS_C\tHGVS_P\n"
            "custom_contig\t100\tA\tT\tgene1\tmissense_variant\tc.1A>T\tp.Lys5Ile\n"
        )
        (pdir / "S1.pangolin.csv").write_text(
            "taxon,lineage,conflict,ambiguity_score\nS1,B.1,None,1.0\n"
        )
        out = self.dir / "out.csv"
        self.mod.main([
            "--bcftools_query_dir", str(qdir), "--snpsift_dir", str(sdir),
            "--pangolin_dir", str(pdir), "--variant_caller", "ivar",
            "--output_file", str(out),
        ])
        with open(out, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["SAMPLE"], "S1")
        self.assertAlmostEqual(float(rows[0]["AF"]), 0.4)
        self.assertEqual(rows[0]["LINEAGE"], "B.1")
        self.assertEqual(rows[0]["CALLER"], "ivar")


if __name__ == "__main__":
    unittest.main()
