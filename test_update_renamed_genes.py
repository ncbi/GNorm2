import csv, os, subprocess, sys, tempfile, unittest
import update_renamed_genes as u

TREE = ("1\tcxorf\n1-1\t21\t9606:*10-500\n2\tins\n3\ttasl\t10090:*99\n4\tfoo\n4-1\t1\t9606:*20\n"
        "5\tbar\n5-1\t2\t9606:*30\n6\tbaz\n6-1\t3\t9606:*40\n7\tinsulin\t9606:50\n8\tqux\n8-1\t5\t9606:*70\n")
INFO = ("#tax_id\tGeneID\tSymbol\tLocusTag\tSynonyms\n" + "".join(
    f"9606\t{g}\t{s}\t-\t{y}\n" for g, s, y in [
        ("10", "TASL", "CXorf21"), ("20", "NEWN4A", "FOO1"), ("30", "BAZ3", "BAR2"),
        ("40", "BAZ3X", "BAZ3"), ("50", "INS", "IDDM"), ("60", "BRANDNEW1", "-"),
        ("70", "LOC70", "QUX5")]))


class T(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(); self.dic = os.path.join(self.d, "D"); os.mkdir(self.dic)
        for n in ("PT_Gene.9606.txt", "PT_Gene.txt"):
            open(os.path.join(self.dic, n), "w").write(TREE)
        self.info = os.path.join(self.d, "g.txt"); open(self.info, "w").write(INFO)
        self.out = os.path.join(self.d, "O")
        subprocess.run([sys.executable, u.__file__, "--dictionary", self.dic, "--gene-info", self.info,
                        "--output", self.out], check=True, capture_output=True)
        self.lines = open(os.path.join(self.out, "PT_Gene.txt")).read().splitlines()
        self.rep = {r["current_symbol"]: r["action"] for r in csv.DictReader(
            open(os.path.join(self.out, "renamed_genes.9606.tsv")), delimiter="\t")}

    def test_merges_with_other_species_entry(self):
        self.assertIn("3\ttasl\t10090:*99|9606:*10-500", self.lines)

    def test_new_path_is_appended_densely(self):
        self.assertEqual(self.lines[-3:], ["9\tnewn", "9-1\t4", "9-1-1\ta\t9606:*20"])

    def test_name_of_another_gene_needs_review(self):
        self.assertTrue(self.rep["BAZ3"].startswith("review"))
        self.assertIn("6-1\t3\t9606:*40", self.lines)

    def test_deliberate_omission_and_new_gene_left_alone(self):
        self.assertTrue(self.rep["INS"].startswith("skip"))
        self.assertIn("2\tins", self.lines)
        self.assertNotIn("BRANDNEW1", self.rep)
        self.assertTrue(self.rep["LOC70"].startswith("skip"))

    def test_input_untouched(self):
        self.assertEqual(open(os.path.join(self.dic, "PT_Gene.txt")).read(), TREE)

    def test_tokens_match_java(self):
        self.assertEqual(u.tokens("C1orf112"), ("c", "1", "orf", "112"))
        self.assertEqual(u.tokens("TGF-beta 1"), ("tgfbeta", "1"))


if __name__ == "__main__":
    unittest.main()
