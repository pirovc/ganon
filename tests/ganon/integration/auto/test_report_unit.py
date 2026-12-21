"""
Unit tests for ganon.report.

The tests use small, self-contained fixtures (a hand-written .tax and .rep
file) so no database has to be built and no external data is downloaded.
Pure helper functions are exercised directly and the public ``report`` entry
point is exercised through ``Config("report", ...)`` in the same way the
integration tests do.
"""

import contextlib
import io
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from multitax import CustomTx

from ganon.config import Config
from ganon.report import (
    build_report_tree,
    check_orphan_nodes,
    check_valid_counts,
    count_targets,
    cummulative_perc_tree,
    cummulative_sum_tree,
    define_ranks,
    define_tre_output,
    filter_report,
    generate_report_lines,
    merge_reports,
    parse_rep,
    parse_tax,
    print_report,
    print_stats,
    remove_hierarchy,
    report,
    sort_report,
    validate_grouped_ranks,
)


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

# root
# +-- Bacteria (domain)
#     +-- Firmicutes (phylum) ... Bacillus subtilis (species)
#     +-- Proteobacteria (phylum) ... Escherichia coli (species)
SIMPLE_TREE = [
    ("2", "1", "Bacteria", "domain"),
    ("3", "2", "Firmicutes", "phylum"),
    ("4", "3", "Bacilli", "class"),
    ("5", "4", "Bacillales", "order"),
    ("6", "5", "Bacillaceae", "family"),
    ("7", "6", "Bacillus", "genus"),
    ("8", "7", "Bacillus subtilis", "species"),
    ("9", "2", "Proteobacteria", "phylum"),
    ("10", "9", "Gammaproteobacteria", "class"),
    ("11", "10", "Enterobacterales", "order"),
    ("12", "11", "Enterobacteriaceae", "family"),
    ("13", "12", "Escherichia", "genus"),
    ("14", "13", "Escherichia coli", "species"),
]

SIMPLE_SIZES = {
    "1": 1000,
    "2": 500,
    "3": 300,
    "4": 200,
    "5": 150,
    "6": 100,
    "7": 50,
    "8": 5,
    "9": 400,
    "10": 100,
    "11": 100,
    "12": 100,
    "13": 50,
    "14": 5,
}

SIMPLE_TAX_TEXT = (
    "1\t0\tno rank\troot\t1000\n"
    "2\t1\tdomain\tBacteria\t500\n"
    "3\t2\tphylum\tFirmicutes\t300\n"
    "4\t3\tclass\tBacilli\t200\n"
    "5\t4\torder\tBacillales\t150\n"
    "6\t5\tfamily\tBacillaceae\t100\n"
    "7\t6\tgenus\tBacillus\t50\n"
    "8\t7\tspecies\tBacillus subtilis\t5\n"
    "9\t2\tphylum\tProteobacteria\t400\n"
    "10\t9\tclass\tGammaproteobacteria\t100\n"
    "11\t10\torder\tEnterobacterales\t100\n"
    "12\t11\tfamily\tEnterobacteriaceae\t100\n"
    "13\t12\tgenus\tEscherichia\t50\n"
    "14\t13\tspecies\tEscherichia coli\t5\n"
)

# 12 classified reads + 2 unclassified reads.
SIMPLE_REP_TEXT = (
    "A\t8\t6\t4\t2\n"
    "A\t14\t3\t2\t1\n"
    "A\t13\t2\t0\t2\n"
    "A\t7\t1\t1\t0\n"
    "#total_classified\t12\n"
    "#total_unclassified\t2\n"
)

# Two mutually exclusive alternative ranks ("domain" or "kingdom"), which is
# what grouped ranks are meant for.
GROUPED_TAX_TEXT = (
    "1\t0\tno rank\troot\t1000\n"
    "2\t1\tdomain\tBacteria\t500\n"
    "3\t2\tspecies\tBacillus subtilis\t5\n"
    "4\t1\tkingdom\tFungi\t400\n"
    "5\t4\tspecies\tSaccharomyces cerevisiae\t5\n"
)

GROUPED_REP_TEXT = (
    "A\t3\t6\t4\t2\nA\t5\t3\t2\t1\n#total_classified\t9\n#total_unclassified\t1\n"
)

DEFAULT_RANKS = [
    "root",
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]


def build_tax(tree):
    """Build an in-memory CustomTx from (node, parent, name, rank) tuples."""
    tax = CustomTx(
        undefined_node="",
        undefined_rank="na",
        undefined_name="",
        root_node="1",
        root_name="root",
        root_rank="root",
        empty=True,
    )
    for node, parent, name, rank in tree:
        tax.add(node, parent, name, rank)
    tax.check_consistency()
    tax.build_lineages()
    return tax


def simple_cfg(**kwargs):
    """Minimal config accepted by the report helper functions."""
    values = {
        "report_type": "reads",
        "output_format": "tsv",
        "normalize": False,
        "sort": "",
        "ranks_abundance": ["all"],
        "quiet": True,
        "top_percentile": 0,
        "min_count": 0,
        "max_count": 0,
        "taxids": [],
        "names": [],
        "names_with": [],
        "no_orphan": False,
    }
    values.update(kwargs)
    return SimpleNamespace(**values)


class ReportTestCase(unittest.TestCase):
    """Common fixture handling for report tests."""

    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.dir = Path(self._tmpdir.name)
        self.tax = self.write("fixture.tax", SIMPLE_TAX_TEXT)
        self.rep = self.write("fixture.rep", SIMPLE_REP_TEXT)

    def tearDown(self):
        self._tmpdir.cleanup()

    def write(self, name, text):
        path = self.dir / name
        path.write_text(text)
        return path

    def read(self, name):
        return (self.dir / name).read_text()

    def exists(self, name):
        return (self.dir / name).is_file()

    def make_cfg(self, **kwargs):
        params = {
            "input": str(self.rep),
            "db_prefix": [str(self.tax)],
            "output_prefix": str(self.dir / "out"),
            "report_type": "reads",
            "quiet": True,
        }
        params.update(kwargs)
        return Config("report", **params)

    def run_report(self, cfg):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            result = report(cfg)
        return result, stderr.getvalue()

    def tre_lines(self, name="out.tre"):
        return self.read(name).splitlines()

    def tre_targets(self, name="out.tre"):
        """Return the second column (target) of every row."""
        return [line.split("\t")[1] for line in self.tre_lines(name)]

    def tre_ranks(self, name="out.tre"):
        return [line.split("\t")[0] for line in self.tre_lines(name)]

    def parsed_simple(self, normalize=False):
        reports, counts = parse_rep(str(self.rep), normalize)
        return reports, counts

    def simple_report_tree(self, **cfg_kwargs):
        tax, genome_sizes = parse_tax([str(self.tax)])
        reports, counts = self.parsed_simple()
        cfg = simple_cfg(**cfg_kwargs)
        total, tree_cum_counts, tree_cum_perc = build_report_tree(
            cfg, reports["A"], counts, tax, genome_sizes
        )
        return (
            cfg,
            tax,
            genome_sizes,
            reports,
            counts,
            total,
            tree_cum_counts,
            tree_cum_perc,
        )


# ---------------------------------------------------------------------------
# parse_rep
# ---------------------------------------------------------------------------


class TestParseRep(ReportTestCase):
    def test_counts_and_reports(self):
        reports, counts = self.parsed_simple()

        self.assertEqual(
            reports["A"]["8"],
            {"direct_matches": 6, "unique_reads": 4, "lca_reads": 2},
        )
        self.assertEqual(counts["A"], {"matches": 12, "reads": 12})
        self.assertEqual(
            counts["total"], {"matches": 12, "reads": 12, "unclassified": 2}
        )

    def test_duplicate_targets_are_accumulated(self):
        rep = self.write(
            "dup.rep",
            "A\t8\t1\t1\t0\nA\t8\t2\t1\t1\n"
            "#total_classified\t3\n#total_unclassified\t0\n",
        )
        reports, counts = parse_rep(str(rep), False)

        self.assertEqual(
            reports["A"]["8"],
            {"direct_matches": 3, "unique_reads": 2, "lca_reads": 1},
        )
        self.assertEqual(counts["A"], {"matches": 3, "reads": 3})

    def test_multiple_hierarchies_are_kept_separate(self):
        rep = self.write(
            "split.rep",
            "A\t8\t2\t1\t1\nB\t14\t3\t2\t1\n"
            "#total_classified\t6\n#total_unclassified\t0\n",
        )
        reports, counts = parse_rep(str(rep), False)

        self.assertEqual(set(reports), {"A", "B"})
        self.assertEqual(counts["A"], {"matches": 2, "reads": 2})
        self.assertEqual(counts["B"], {"matches": 3, "reads": 3})
        self.assertEqual(counts["total"]["reads"], 6)

    def test_normalize_zeroes_unclassified(self):
        reports, counts = parse_rep(str(self.rep), True)

        self.assertEqual(counts["total"]["unclassified"], 0)
        # classified reads are untouched by --normalize
        self.assertEqual(counts["total"]["reads"], 12)

    def test_totals_only_file(self):
        rep = self.write("totals.rep", "#total_classified\t5\n#total_unclassified\t1\n")
        reports, counts = parse_rep(str(rep), False)

        self.assertEqual(reports, {})
        self.assertEqual(counts["total"], {"matches": 0, "reads": 5, "unclassified": 1})


# ---------------------------------------------------------------------------
# parse_tax
# ---------------------------------------------------------------------------


class TestParseTax(ReportTestCase):
    def test_appends_tax_extension(self):
        prefix = str(self.tax.with_suffix(""))
        tax, genome_sizes = parse_tax([prefix])

        self.assertEqual(tax.name("8"), "Bacillus subtilis")
        self.assertEqual(genome_sizes["8"], 5)

    def test_keeps_existing_tax_extension(self):
        tax, genome_sizes = parse_tax([str(self.tax)])

        self.assertEqual(tax.name("14"), "Escherichia coli")
        self.assertEqual(genome_sizes["14"], 5)

    def test_genome_sizes_are_parsed_for_all_nodes(self):
        _, genome_sizes = parse_tax([str(self.tax)])

        self.assertEqual(genome_sizes["1"], 1000)
        self.assertEqual(genome_sizes["7"], 50)
        self.assertEqual(set(genome_sizes), {str(i) for i in range(1, 15)})

    def test_root_configuration(self):
        tax, _ = parse_tax([str(self.tax)])

        self.assertEqual(tax.root_node, "1")
        self.assertEqual(tax.root_name, "root")
        self.assertEqual(tax.root_rank, "root")
        self.assertEqual(tax.rank("1"), "root")


# ---------------------------------------------------------------------------
# define_ranks
# ---------------------------------------------------------------------------


class TestDefineRanks(unittest.TestCase):
    def test_default_ranks(self):
        fixed, grouped = define_ranks(DEFAULT_RANKS, [], "root")
        self.assertEqual(fixed, DEFAULT_RANKS)
        self.assertEqual(grouped, [])

    def test_empty_string_uses_default_ranks(self):
        fixed, grouped = define_ranks(DEFAULT_RANKS, [""], "root")
        self.assertEqual(fixed, DEFAULT_RANKS)
        self.assertEqual(grouped, [])

    def test_all_means_no_fixed_ranks(self):
        fixed, grouped = define_ranks(DEFAULT_RANKS, ["all"], "root")
        self.assertEqual(fixed, [])
        self.assertEqual(grouped, [])

    def test_custom_ranks_prepend_root(self):
        fixed, grouped = define_ranks(DEFAULT_RANKS, ["species", "genus"], "root")
        self.assertEqual(fixed, ["root", "species", "genus"])
        self.assertEqual(grouped, [])

    def test_grouped_ranks(self):
        fixed, grouped = define_ranks(
            DEFAULT_RANKS, ["domain,realm", "kingdom"], "root"
        )
        self.assertEqual(fixed, ["root", "domain", "realm", "kingdom"])
        self.assertEqual(grouped, [["root"], ["domain", "realm"], ["kingdom"]])


# ---------------------------------------------------------------------------
# define_tre_output
# ---------------------------------------------------------------------------


class TestDefineTreOutput(unittest.TestCase):
    def test_single_file_with_output_prefix(self):
        self.assertEqual(
            define_tre_output("/data/sample.rep", "/out/prefix", 1), "/out/prefix"
        )

    def test_multiple_files_append_input_stem(self):
        self.assertEqual(
            define_tre_output("/data/sample.rep", "/out/prefix", 2),
            "/out/prefixsample",
        )

    def test_without_output_prefix_uses_input(self):
        self.assertEqual(define_tre_output("/data/sample.rep", "", 1), "/data/sample")

    def test_empty_output_prefix_uses_input(self):
        self.assertEqual(define_tre_output("/data/sample.rep", "", 2), "/data/sample")


# ---------------------------------------------------------------------------
# validate_grouped_ranks
# ---------------------------------------------------------------------------


class TestValidateGroupedRanks(ReportTestCase):
    def setUp(self):
        super().setUp()
        self.grouped_tax = build_tax(
            [
                ("2", "1", "Bacteria", "domain"),
                ("3", "2", "Bacillus subtilis", "species"),
                ("4", "1", "Fungi", "kingdom"),
                ("5", "4", "Saccharomyces cerevisiae", "species"),
            ]
        )

    def test_disjoint_ranks_are_valid(self):
        self.assertTrue(
            validate_grouped_ranks([["domain", "kingdom"]], self.grouped_tax)
        )

    def test_overlapping_ranks_are_invalid(self):
        self.assertFalse(
            validate_grouped_ranks([["domain", "species"]], self.grouped_tax)
        )

    def test_single_rank_groups_are_ignored(self):
        self.assertTrue(
            validate_grouped_ranks([["domain"], ["kingdom"]], self.grouped_tax)
        )

    def test_no_groups(self):
        self.assertTrue(validate_grouped_ranks([], self.grouped_tax))


# ---------------------------------------------------------------------------
# check_orphan_nodes
# ---------------------------------------------------------------------------


class TestCheckOrphanNodes(ReportTestCase):
    def orphan_reports(self, node="999999"):
        return {"A": {node: {"direct_matches": 3, "unique_reads": 2, "lca_reads": 1}}}

    def test_no_orphans_returns_original_tax(self):
        tax, _ = parse_tax([str(self.tax)])
        reports = {"A": {"8": {"direct_matches": 1, "unique_reads": 1, "lca_reads": 0}}}

        new_tax, orphans = check_orphan_nodes(reports, tax, False, True)

        self.assertIs(new_tax, tax)
        self.assertEqual(orphans, set())

    def test_orphan_is_added_to_a_copy_of_the_taxonomy(self):
        tax, _ = parse_tax([str(self.tax)])
        new_tax, orphans = check_orphan_nodes(self.orphan_reports(), tax, False, True)

        self.assertEqual(orphans, {"999999"})
        self.assertIsNot(new_tax, tax)
        self.assertEqual(tax.latest("999999"), tax.undefined_node)
        self.assertEqual(new_tax.latest("999999"), "999999")
        self.assertEqual(new_tax.rank("999999"), tax.undefined_rank)

    def test_warning_is_printed(self):
        tax, _ = parse_tax([str(self.tax)])
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            check_orphan_nodes(self.orphan_reports(), tax, False, False)

        self.assertIn("1 not found in the taxonomy", stderr.getvalue())
        self.assertIn("--no-orphan", stderr.getvalue())

    def test_no_orphan_flag_skips_warning(self):
        tax, _ = parse_tax([str(self.tax)])
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            check_orphan_nodes(self.orphan_reports(), tax, True, False)

        self.assertEqual(stderr.getvalue(), "")

    def test_quiet_suppresses_warning(self):
        tax, _ = parse_tax([str(self.tax)])
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            check_orphan_nodes(self.orphan_reports(), tax, False, True)

        self.assertEqual(stderr.getvalue(), "")

    def test_multiple_orphans_are_counted(self):
        tax, _ = parse_tax([str(self.tax)])
        reports = {
            "A": {
                "999": {"direct_matches": 1, "unique_reads": 1, "lca_reads": 0},
                "1000": {"direct_matches": 1, "unique_reads": 1, "lca_reads": 0},
            }
        }
        new_tax, orphans = check_orphan_nodes(reports, tax, False, True)

        self.assertEqual(orphans, {"999", "1000"})
        self.assertEqual(new_tax.latest("999"), "999")
        self.assertEqual(new_tax.latest("1000"), "1000")


# ---------------------------------------------------------------------------
# count_targets / cumulative trees
# ---------------------------------------------------------------------------


class TestCountTargets(unittest.TestCase):
    def test_reads_use_unique_plus_lca(self):
        report = {
            "a": {"direct_matches": 10, "unique_reads": 3, "lca_reads": 2},
            "b": {"direct_matches": 4, "unique_reads": 0, "lca_reads": 0},
        }
        self.assertEqual(count_targets(report, "reads"), {"a": 5})
        self.assertEqual(count_targets(report, "abundance"), {"a": 5})

    def test_matches_use_direct_matches(self):
        report = {
            "a": {"direct_matches": 10, "unique_reads": 3, "lca_reads": 2},
            "b": {"direct_matches": 4, "unique_reads": 0, "lca_reads": 0},
        }
        self.assertEqual(count_targets(report, "matches"), {"a": 10, "b": 4})

    def test_zero_counts_are_dropped(self):
        report = {"a": {"direct_matches": 0, "unique_reads": 0, "lca_reads": 0}}
        self.assertEqual(count_targets(report, "reads"), {})
        self.assertEqual(count_targets(report, "matches"), {})


class TestCumulativeTrees(ReportTestCase):
    def setUp(self):
        super().setUp()
        self.tax = build_tax(SIMPLE_TREE)

    def test_cumulative_sum_walks_up_the_lineage(self):
        result = cummulative_sum_tree({"8": 6, "14": 3}, self.tax)

        self.assertEqual(result["1"], 9)
        self.assertEqual(result["2"], 9)
        self.assertEqual(result["3"], 6)
        self.assertEqual(result["9"], 3)
        self.assertEqual(result["8"], 6)
        self.assertEqual(result["14"], 3)

    def test_cumulative_perc_divides_by_total(self):
        result = cummulative_perc_tree({"1": 9, "8": 6, "14": 3}, 9)

        self.assertAlmostEqual(result["1"], 1.0)
        self.assertAlmostEqual(result["8"], 6 / 9)
        self.assertAlmostEqual(result["14"], 3 / 9)


# ---------------------------------------------------------------------------
# build_report_tree
# ---------------------------------------------------------------------------


class TestBuildReportTree(ReportTestCase):
    def test_reads_total_includes_unclassified(self):
        cfg, tax, gs, reports, counts, total, tcc, tcp = self.simple_report_tree()

        self.assertEqual(total, 14)
        self.assertEqual(tcc["1"], 12)
        self.assertAlmostEqual(tcp["1"], 12 / 14)

    def test_matches_total_is_total_matches(self):
        (
            cfg,
            tax,
            gs,
            reports,
            counts,
            total,
            tcc,
            tcp,
        ) = self.simple_report_tree(report_type="matches")

        self.assertEqual(total, 12)
        self.assertEqual(tcc["1"], 12)
        self.assertAlmostEqual(tcp["1"], 1.0)

    def test_abundance_keeps_raw_counts_but_scales_percentages(self):
        (
            cfg,
            tax,
            gs,
            reports,
            counts,
            total,
            tcc,
            tcp,
        ) = self.simple_report_tree(report_type="abundance")

        self.assertEqual(total, 14)
        # Reported counts are not corrected
        self.assertEqual(tcc["8"], 6)
        self.assertEqual(tcc["14"], 3)
        # Percentages are corrected by genome size
        self.assertAlmostEqual(tcp["8"], 7.741935 / 14, places=5)
        self.assertAlmostEqual(tcp["14"], 3.870968 / 14, places=5)
        self.assertAlmostEqual(tcp["1"], 12 / 14)

    def test_all_nodes_are_returned_in_the_tree(self):
        cfg, tax, gs, reports, counts, total, tcc, tcp = self.simple_report_tree()

        expected = {str(i) for i in range(1, 15)}
        self.assertEqual(set(tcc), expected)
        self.assertEqual(set(tcp), expected)


# ---------------------------------------------------------------------------
# generate_report_lines
# ---------------------------------------------------------------------------


class TestGenerateReportLines(ReportTestCase):
    def generate(self, **cfg_kwargs):
        user_ranks = cfg_kwargs.pop("ranks", [])
        (
            cfg,
            tax,
            gs,
            reports,
            counts,
            total,
            tcc,
            tcp,
        ) = self.simple_report_tree(**cfg_kwargs)
        fixed_ranks, grouped_ranks = define_ranks(DEFAULT_RANKS, user_ranks, "root")
        lines, rank_stats = generate_report_lines(
            cfg,
            reports["A"],
            total,
            tax,
            tcc,
            tcp,
            counts,
            fixed_ranks,
            grouped_ranks,
            "/tmp/out.tre",
        )
        return cfg, lines, rank_stats, fixed_ranks, grouped_ranks

    def test_unclassified_line_is_first_for_reads(self):
        _, lines, _, _, _ = self.generate()

        self.assertEqual(
            lines[0],
            [
                "unclassified",
                "-",
                "-",
                "unclassified",
                "0",
                "0",
                "0",
                "2",
                "14.28571",
            ],
        )
        self.assertEqual(lines[1][0], "root")

    def test_matches_have_no_unclassified_line(self):
        _, lines, _, _, _ = self.generate(report_type="matches")

        self.assertNotIn("unclassified", [line[0] for line in lines])
        self.assertEqual(lines[0][0], "root")

    def test_normalize_has_no_unclassified_line(self):
        _, lines, _, _, _ = self.generate(normalize=True)

        self.assertNotIn("unclassified", [line[0] for line in lines])

    def test_bioboxes_headers_and_no_root_row(self):
        _, lines, _, _, _ = self.generate(output_format="bioboxes")

        self.assertEqual(lines[0], ["@Version:0.10.0"])
        self.assertEqual(lines[1], ["@SampleID:/tmp/out.tre"])
        self.assertEqual(
            lines[2], ["@Ranks:domain|phylum|class|order|family|genus|species"]
        )
        self.assertEqual(lines[3], ["@Taxonomy:" + str(self.tax)])
        self.assertEqual(lines[4], ["@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE"])
        # Root is not reported in bioboxes format
        self.assertNotIn("1", [line[0] for line in lines[5:]])
        self.assertIn("8", [line[0] for line in lines[5:]])

    def test_rank_stats_are_initialized_for_all_fixed_ranks(self):
        _, _, rank_stats, fixed_ranks, _ = self.generate()

        self.assertEqual(set(rank_stats), set(fixed_ranks))

    def test_grouped_ranks_are_reported_at_the_same_level(self):
        grouped_tax = self.write("grouped.tax", GROUPED_TAX_TEXT)
        grouped_rep = self.write("grouped.rep", GROUPED_REP_TEXT)

        tax, gs = parse_tax([str(grouped_tax)])
        reports, counts = parse_rep(str(grouped_rep), False)
        cfg = simple_cfg()
        total, tcc, tcp = build_report_tree(cfg, reports["A"], counts, tax, gs)
        fixed_ranks, grouped_ranks = define_ranks(
            DEFAULT_RANKS, ["domain,kingdom"], "root"
        )
        tcc = filter_report(cfg, tax, tcc, tcp, fixed_ranks, DEFAULT_RANKS, set())

        lines, rank_stats = generate_report_lines(
            cfg,
            reports["A"],
            total,
            tax,
            tcc,
            tcp,
            counts,
            fixed_ranks,
            grouped_ranks,
            "/tmp/out.tre",
        )

        by_target = {line[1]: line for line in lines if line[0] != "unclassified"}
        self.assertEqual(by_target["2"][0], "domain")
        self.assertEqual(by_target["4"][0], "kingdom")
        self.assertEqual(by_target["2"][2], "1|2")
        self.assertEqual(by_target["4"][2], "1|4")
        self.assertIn("domain", rank_stats)
        self.assertIn("kingdom", rank_stats)


# ---------------------------------------------------------------------------
# merge_reports
# ---------------------------------------------------------------------------


class TestMergeReports(unittest.TestCase):
    def test_single_report_is_returned_unchanged(self):
        single = {"8": {"direct_matches": 6, "unique_reads": 4, "lca_reads": 2}}

        merged = merge_reports({"A": single})

        self.assertIs(merged, single)

    def test_multiple_reports_are_summed(self):
        merged = merge_reports(
            {
                "A": {"8": {"direct_matches": 2, "unique_reads": 1, "lca_reads": 1}},
                "B": {"8": {"direct_matches": 3, "unique_reads": 2, "lca_reads": 1}},
            }
        )

        self.assertEqual(
            merged["8"],
            {"direct_matches": 5, "unique_reads": 3, "lca_reads": 2},
        )

    def test_empty_reports(self):
        self.assertEqual(merge_reports({}), {})


# ---------------------------------------------------------------------------
# filter_report
# ---------------------------------------------------------------------------


class TestFilterReport(ReportTestCase):
    def setUp(self):
        super().setUp()
        (
            self.cfg,
            self.tax,
            self.gs,
            self.reports,
            self.counts,
            self.total,
            self.tcc,
            self.tcp,
        ) = self.simple_report_tree()

    def filtered(self, **kwargs):
        cfg = simple_cfg(**kwargs)
        return filter_report(
            cfg,
            self.tax,
            self.tcc,
            self.tcp,
            DEFAULT_RANKS,
            DEFAULT_RANKS,
            set(),
        )

    def test_root_is_always_kept(self):
        result = filter_report(
            simple_cfg(),
            self.tax,
            self.tcc,
            self.tcp,
            ["root", "species"],
            DEFAULT_RANKS,
            set(),
        )
        self.assertIn("1", result)
        self.assertEqual(set(result), {"1", "8", "14"})

    def test_rank_filter(self):
        result = filter_report(
            simple_cfg(),
            self.tax,
            self.tcc,
            self.tcp,
            ["root", "genus", "species"],
            DEFAULT_RANKS,
            set(),
        )
        self.assertEqual(set(result), {"1", "7", "13", "8", "14"})

    def test_orphans_are_removed_with_no_orphan(self):
        result = filter_report(
            simple_cfg(no_orphan=True),
            self.tax,
            self.tcc,
            self.tcp,
            DEFAULT_RANKS,
            DEFAULT_RANKS,
            {"8"},
        )
        self.assertNotIn("8", result)
        self.assertIn("1", result)

    def test_orphans_are_kept_without_no_orphan(self):
        result = filter_report(
            simple_cfg(no_orphan=False),
            self.tax,
            self.tcc,
            self.tcp,
            DEFAULT_RANKS,
            DEFAULT_RANKS,
            {"8"},
        )
        self.assertIn("8", result)

    def test_names_filter(self):
        self.assertEqual(set(self.filtered(names=["Bacillus"])), {"1", "7"})

    def test_names_with_filter(self):
        self.assertEqual(
            set(self.filtered(names_with=["Bacill"])), {"1", "4", "5", "6", "7", "8"}
        )

    def test_taxids_filter(self):
        self.assertEqual(
            set(self.filtered(taxids=["9"])), {"1", "9", "10", "11", "12", "13", "14"}
        )

    def test_taxids_negation_filter(self):
        # Skip the whole Proteobacteria branch.
        self.assertEqual(
            set(self.filtered(taxids=["^9"])),
            {"1", "2", "3", "4", "5", "6", "7", "8"},
        )

    def test_taxids_negation_keeps_root(self):
        # Root is always reported, even when its lineage is negated.
        self.assertEqual(set(self.filtered(taxids=["^1"])), {"1"})

    def test_taxids_positive_and_negated_are_combined(self):
        # Keep Proteobacteria, but skip Escherichia coli below it.
        self.assertEqual(
            set(self.filtered(taxids=["9", "^14"])),
            {"1", "9", "10", "11", "12", "13"},
        )

    def test_min_count_absolute(self):
        self.assertEqual(
            set(self.filtered(min_count=6)), {"1", "2", "3", "4", "5", "6", "7", "8"}
        )

    def test_min_count_relative(self):
        self.assertEqual(
            set(self.filtered(min_count=0.4)),
            {"1", "2", "3", "4", "5", "6", "7", "8"},
        )

    def test_max_count_absolute(self):
        self.assertEqual(
            set(self.filtered(max_count=5)), {"1", "9", "10", "11", "12", "13", "14"}
        )

    def test_max_count_relative(self):
        self.assertEqual(
            set(self.filtered(max_count=0.4)),
            {"1", "9", "10", "11", "12", "13", "14"},
        )

    def test_top_percentile(self):
        self.assertEqual(
            set(self.filtered(top_percentile=0.3)),
            {"1", "2", "3", "4", "5", "6", "7", "8"},
        )

    def test_filter_messages_are_printed(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            self.filtered(quiet=False, min_count=6)

        self.assertIn("entries ignored with --min-count", stderr.getvalue())

    def test_filter_messages_respect_quiet(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            self.filtered(quiet=True, min_count=6)

        self.assertEqual(stderr.getvalue(), "")


# ---------------------------------------------------------------------------
# sort_report
# ---------------------------------------------------------------------------


class TestSortReport(ReportTestCase):
    def setUp(self):
        super().setUp()
        (
            self.cfg,
            self.tax,
            self.gs,
            self.reports,
            self.counts,
            self.total,
            self.tcc,
            self.tcp,
        ) = self.simple_report_tree()

    def sorted_nodes(self, sort, fixed_ranks):
        return sort_report(
            self.tcc, self.tcp, sort, fixed_ranks, self.tax, self.reports["A"]
        )

    def test_default_sort_with_fixed_ranks_is_by_rank_then_percentage(self):
        self.assertEqual(
            self.sorted_nodes("", DEFAULT_RANKS),
            ["1", "2", "3", "9", "4", "10", "5", "11", "6", "12", "7", "13", "8", "14"],
        )

    def test_default_sort_without_fixed_ranks_is_by_lineage(self):
        self.assertEqual(
            self.sorted_nodes("", []),
            ["1"] + [str(i) for i in range(2, 15)],
        )

    def test_sort_by_lineage(self):
        self.assertEqual(
            self.sorted_nodes("lineage", DEFAULT_RANKS),
            ["1"] + [str(i) for i in range(2, 15)],
        )

    def test_sort_by_rank_with_fixed_ranks(self):
        self.assertEqual(
            self.sorted_nodes("rank", DEFAULT_RANKS),
            ["1", "2", "3", "9", "4", "10", "5", "11", "6", "12", "7", "13", "8", "14"],
        )

    def test_sort_by_rank_without_fixed_ranks_is_alphabetical(self):
        self.assertEqual(
            self.sorted_nodes("rank", []),
            ["1", "4", "10", "2", "6", "12", "7", "13", "5", "11", "3", "9", "8", "14"],
        )

    def test_sort_by_unique(self):
        self.assertEqual(
            self.sorted_nodes("unique", DEFAULT_RANKS),
            ["1", "8", "14", "7", "2", "3", "4", "5", "6", "9", "10", "11", "12", "13"],
        )

    def test_sort_by_count(self):
        self.assertEqual(
            self.sorted_nodes("count", DEFAULT_RANKS),
            ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14"],
        )

    def test_root_is_always_first(self):
        for sort in ["", "rank", "lineage", "unique", "count"]:
            self.assertEqual(self.sorted_nodes(sort, DEFAULT_RANKS)[0], "1")


# ---------------------------------------------------------------------------
# remove_hierarchy
# ---------------------------------------------------------------------------


class TestRemoveHierarchy(unittest.TestCase):
    def setUp(self):
        self.reports = {"A": {"8": {}}, "B": {"14": {}}}
        self.counts = {
            "A": {"reads": 5, "matches": 6},
            "B": {"reads": 3, "matches": 3},
        }

    def test_skip_removes_matching_hierarchy(self):
        remove_hierarchy(self.reports, self.counts, ["A"], [], True)
        self.assertEqual(set(self.reports), {"B"})

    def test_keep_removes_other_hierarchies(self):
        remove_hierarchy(self.reports, self.counts, [], ["B"], True)
        self.assertEqual(set(self.reports), {"B"})

    def test_message_is_printed(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            remove_hierarchy(self.reports, self.counts, ["A"], [], False)

        self.assertIn("skipped 5 reads with 6 matches for A", stderr.getvalue())

    def test_message_respects_quiet(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            remove_hierarchy(self.reports, self.counts, ["A"], [], True)

        self.assertEqual(stderr.getvalue(), "")

    def test_nothing_removed(self):
        remove_hierarchy(self.reports, self.counts, [], [], True)
        self.assertEqual(set(self.reports), {"A", "B"})


# ---------------------------------------------------------------------------
# print_report
# ---------------------------------------------------------------------------


class TestPrintReport(ReportTestCase):
    LINES = [["a", "b"], ["longer", "c"]]

    def test_tsv(self):
        print_report(
            simple_cfg(output_format="tsv"), self.LINES, str(self.dir / "o.tre")
        )
        self.assertEqual(self.read("o.tre"), "a\tb\nlonger\tc\n")

    def test_csv_uses_commas(self):
        print_report(
            simple_cfg(output_format="csv"), self.LINES, str(self.dir / "o.tre")
        )
        self.assertEqual(self.read("o.tre"), "a,b\nlonger,c\n")

    def test_text_is_padded(self):
        print_report(
            simple_cfg(output_format="text"), self.LINES, str(self.dir / "o.tre")
        )
        self.assertEqual(self.read("o.tre"), "a     \tb\nlonger\tc\n")

    def test_bioboxes_uses_tabs(self):
        print_report(
            simple_cfg(output_format="bioboxes"), self.LINES, str(self.dir / "o.tre")
        )
        self.assertEqual(self.read("o.tre"), "a\tb\nlonger\tc\n")

    def test_empty_report_lines(self):
        print_report(simple_cfg(output_format="text"), [], str(self.dir / "o.tre"))
        self.assertEqual(self.read("o.tre"), "")

    def test_existing_file_is_truncated(self):
        path = self.write("o.tre", "STALE CONTENT\n")
        print_report(simple_cfg(), [["a", "b"]], str(path))
        self.assertEqual(self.read("o.tre"), "a\tb\n")


# ---------------------------------------------------------------------------
# print_stats
# ---------------------------------------------------------------------------


class TestPrintStats(unittest.TestCase):
    RANK_STATS = {
        "root": {"unique": 0, "shared": 0, "children": 12, "total": 12},
        "species": {"unique": 6, "shared": 3, "children": 0, "total": 9},
    }

    def test_stats_are_printed(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            print_stats(self.RANK_STATS, 12, quiet=False)

        output = stderr.getvalue()
        self.assertIn("unique", output)
        self.assertIn("root", output)
        self.assertIn("species", output)
        self.assertIn("100%", output)
        self.assertIn("75%", output)

    def test_quiet_suppresses_stats(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            print_stats(self.RANK_STATS, 12, quiet=True)

        self.assertEqual(stderr.getvalue(), "")

    def test_single_rank(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            print_stats(
                {"root": {"unique": 0, "shared": 0, "children": 1, "total": 1}},
                1,
                quiet=False,
            )

        self.assertIn("100%", stderr.getvalue())


# ---------------------------------------------------------------------------
# check_valid_counts
# ---------------------------------------------------------------------------


class TestCheckValidCounts(ReportTestCase):
    def counts(self, matches=0, reads=0, unclassified=0):
        return {
            "total": {
                "matches": matches,
                "reads": reads,
                "unclassified": unclassified,
            }
        }

    def test_valid_reads(self):
        path = self.dir / "valid.tre"
        self.assertTrue(
            check_valid_counts(simple_cfg(), "", self.counts(reads=5), str(path))
        )
        self.assertFalse(path.exists())

    def test_reads_with_only_unclassified_is_valid(self):
        path = self.dir / "valid.tre"
        self.assertTrue(
            check_valid_counts(simple_cfg(), "", self.counts(unclassified=3), str(path))
        )

    def test_zero_reads_is_invalid(self):
        path = self.dir / "empty.tre"
        self.assertFalse(check_valid_counts(simple_cfg(), "", self.counts(), str(path)))
        self.assertTrue(path.exists())
        self.assertEqual(path.read_text(), "")

    def test_matches_zero_is_invalid(self):
        path = self.dir / "empty.tre"
        self.assertFalse(
            check_valid_counts(
                simple_cfg(report_type="matches"),
                "",
                self.counts(matches=0, reads=5),
                str(path),
            )
        )
        self.assertTrue(path.exists())

    def test_matches_without_reads_is_valid(self):
        path = self.dir / "valid.tre"
        self.assertTrue(
            check_valid_counts(
                simple_cfg(report_type="matches"),
                "",
                self.counts(matches=5, reads=0),
                str(path),
            )
        )

    def test_stale_file_is_truncated(self):
        path = self.write("empty.tre", "STALE CONTENT\n")
        check_valid_counts(simple_cfg(), "", self.counts(), str(path))
        self.assertEqual(path.read_text(), "")

    def test_warning_is_printed(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            check_valid_counts(
                simple_cfg(quiet=False),
                "",
                self.counts(),
                str(self.dir / "empty.tre"),
            )
        self.assertIn("no valid assignments to report", stderr.getvalue())

    def test_warning_respects_quiet(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            check_valid_counts(
                simple_cfg(quiet=True),
                "",
                self.counts(),
                str(self.dir / "empty.tre"),
            )
        self.assertEqual(stderr.getvalue(), "")

    def test_split_hierarchy_uses_per_hierarchy_counts(self):
        counts = {
            "A": {"matches": 0, "reads": 0},
            "B": {"matches": 0, "reads": 3},
            "total": {"matches": 0, "reads": 3, "unclassified": 0},
        }
        self.assertFalse(
            check_valid_counts(simple_cfg(), "A", counts, str(self.dir / "a.tre"))
        )
        self.assertTrue(
            check_valid_counts(simple_cfg(), "B", counts, str(self.dir / "b.tre"))
        )


# ---------------------------------------------------------------------------
# report() end-to-end
# ---------------------------------------------------------------------------


class TestReport(ReportTestCase):
    def test_basic_reads_report(self):
        result, _ = self.run_report(self.make_cfg())

        self.assertTrue(result)
        lines = self.tre_lines()
        self.assertEqual(
            lines[0],
            "unclassified\t-\t-\tunclassified\t0\t0\t0\t2\t14.28571",
        )
        self.assertEqual(lines[1], "root\t1\t1\troot\t0\t0\t12\t12\t85.71429")
        self.assertEqual(
            lines[-1],
            "species\t14\t1|2|9|10|11|12|13|14\tEscherichia coli\t2\t1\t0\t3\t21.42857",
        )

    def test_abundance_report_corrects_percentages(self):
        result, _ = self.run_report(self.make_cfg(report_type="abundance"))

        self.assertTrue(result)
        rows = {line.split("\t")[1]: line.split("\t") for line in self.tre_lines()}
        self.assertEqual(rows["1"][7], "12")
        self.assertAlmostEqual(float(rows["8"][8]), 55.29954, places=5)
        self.assertAlmostEqual(float(rows["14"][8]), 27.64977, places=5)

    def test_matches_report_has_no_unclassified_line(self):
        result, _ = self.run_report(self.make_cfg(report_type="matches"))

        self.assertTrue(result)
        self.assertNotIn("unclassified", self.tre_ranks())
        self.assertEqual(self.tre_lines()[0].split("\t")[1], "1")

    def test_empty_report_has_unclassified_line(self):
        empty = self.write(
            "empty.rep", "#total_classified\t0\n#total_unclassified\t3\n"
        )
        result, _ = self.run_report(self.make_cfg(input=str(empty)))

        self.assertTrue(result)
        self.assertEqual(
            self.tre_lines(),
            ["unclassified\t-\t-\tunclassified\t0\t0\t0\t3\t100.00000"],
        )

    def test_empty_matches_report_is_empty_file(self):
        empty = self.write(
            "empty.rep", "#total_classified\t0\n#total_unclassified\t3\n"
        )
        cfg = self.make_cfg(input=str(empty), report_type="matches")
        result, _ = self.run_report(cfg)

        self.assertTrue(result)
        self.assertTrue((self.dir / "out.tre").exists())
        self.assertEqual(self.read("out.tre"), "")

    def test_stale_output_is_truncated(self):
        self.write("out.tre", "STALE CONTENT\n")
        self.run_report(self.make_cfg())

        self.assertNotIn("STALE", self.read("out.tre"))
        self.assertTrue(self.read("out.tre").startswith("unclassified"))

    def test_normalize_removes_unclassified_and_rescales(self):
        result, _ = self.run_report(self.make_cfg(normalize=True))

        self.assertTrue(result)
        self.assertNotIn("unclassified", self.tre_ranks())
        self.assertEqual(
            self.tre_lines()[0], "root\t1\t1\troot\t0\t0\t12\t12\t100.00000"
        )

    def test_ranks_all_reports_every_level(self):
        result, _ = self.run_report(self.make_cfg(ranks=["all"]))

        self.assertTrue(result)
        ranks = self.tre_ranks()
        self.assertIn("class", ranks)
        self.assertIn("species", ranks)
        self.assertNotIn("assembly", ranks)
        self.assertEqual(ranks[1], "root")

    def test_custom_ranks(self):
        result, _ = self.run_report(self.make_cfg(ranks=["species"]))

        self.assertTrue(result)
        self.assertEqual(
            self.tre_ranks(), ["unclassified", "root", "species", "species"]
        )
        self.assertEqual(self.tre_targets(), ["-", "1", "8", "14"])

    def test_taxids_negation(self):
        # Skip the Proteobacteria branch (9) but keep the Firmicutes one (3).
        result, _ = self.run_report(self.make_cfg(ranks=["all"], taxids=["^9"]))

        self.assertTrue(result)
        targets = set(self.tre_targets())
        self.assertIn("8", targets)
        self.assertIn("2", targets)
        self.assertFalse(targets & {"9", "10", "11", "12", "13", "14"})

    def test_grouped_ranks(self):
        tax = self.write("grouped.tax", GROUPED_TAX_TEXT)
        rep = self.write("grouped.rep", GROUPED_REP_TEXT)
        cfg = self.make_cfg(
            input=str(rep),
            db_prefix=[str(tax)],
            ranks=["domain,kingdom"],
        )
        result, _ = self.run_report(cfg)

        self.assertTrue(result)
        ranks = self.tre_ranks()
        self.assertIn("domain", ranks)
        self.assertIn("kingdom", ranks)
        self.assertNotIn("na", ranks)

    def test_invalid_grouped_ranks(self):
        result, stderr = self.run_report(
            self.make_cfg(ranks=["domain,species"], quiet=False)
        )

        self.assertFalse(result)
        self.assertIn("grouped ranks share", stderr)

    def test_split_hierarchy(self):
        rep = self.write(
            "split.rep",
            "A\t8\t6\t4\t2\nA\t7\t1\t1\t0\n"
            "B\t14\t3\t2\t1\n#total_classified\t9\n#total_unclassified\t1\n",
        )
        result, _ = self.run_report(self.make_cfg(input=str(rep), split_hierarchy=True))

        self.assertTrue(result)
        self.assertTrue(self.exists("out.A.tre"))
        self.assertTrue(self.exists("out.B.tre"))
        self.assertIn("unclassified", self.tre_ranks("out.A.tre"))
        self.assertIn("unclassified", self.tre_ranks("out.B.tre"))
        self.assertIn("8", self.tre_targets("out.A.tre"))
        self.assertIn("14", self.tre_targets("out.B.tre"))

    def test_skip_hierarchy(self):
        rep = self.write(
            "split.rep",
            "A\t8\t6\t4\t2\nB\t14\t3\t2\t1\n"
            "#total_classified\t9\n#total_unclassified\t1\n",
        )
        result, stderr = self.run_report(
            self.make_cfg(
                input=str(rep), split_hierarchy=True, skip_hierarchy=["A"], quiet=False
            )
        )

        self.assertTrue(result)
        self.assertFalse(self.exists("out.A.tre"))
        self.assertTrue(self.exists("out.B.tre"))
        self.assertIn("skipped", stderr)

    def test_keep_hierarchy(self):
        rep = self.write(
            "split.rep",
            "A\t8\t6\t4\t2\nB\t14\t3\t2\t1\n"
            "#total_classified\t9\n#total_unclassified\t1\n",
        )
        result, _ = self.run_report(
            self.make_cfg(input=str(rep), split_hierarchy=True, keep_hierarchy=["B"])
        )

        self.assertTrue(result)
        self.assertFalse(self.exists("out.A.tre"))
        self.assertTrue(self.exists("out.B.tre"))

    def test_orphan_is_reported_as_na(self):
        rep = self.write(
            "orphan.rep",
            "A\t999999\t3\t2\t1\n#total_classified\t3\n#total_unclassified\t1\n",
        )
        result, stderr = self.run_report(
            self.make_cfg(input=str(rep), ranks=["all"], quiet=False)
        )

        self.assertTrue(result)
        self.assertIn("na", self.tre_ranks())
        self.assertIn("999999", self.tre_targets())
        self.assertIn("not found in the taxonomy", stderr)

    def test_no_orphan_omits_orphan_and_warning(self):
        rep = self.write(
            "orphan.rep",
            "A\t999999\t3\t2\t1\n#total_classified\t3\n#total_unclassified\t1\n",
        )
        result, stderr = self.run_report(
            self.make_cfg(input=str(rep), ranks=["all"], no_orphan=True, quiet=False)
        )

        self.assertTrue(result)
        self.assertNotIn("na", self.tre_ranks())
        self.assertNotIn("999999", self.tre_targets())
        self.assertNotIn("not found in the taxonomy", stderr)

    def test_no_orphan_is_consistent_across_input_files(self):
        rep1 = self.write(
            "orph1.rep",
            "A\t999999\t2\t2\t0\n#total_classified\t2\n#total_unclassified\t3\n",
        )
        rep2 = self.write(
            "orph2.rep",
            "A\t999999\t4\t4\t0\n#total_classified\t4\n#total_unclassified\t1\n",
        )
        result, _ = self.run_report(
            self.make_cfg(
                input=[str(rep1), str(rep2)],
                ranks=["all"],
                no_orphan=True,
            )
        )

        self.assertTrue(result)
        for name in ["outorph1.tre", "outorph2.tre"]:
            self.assertTrue(self.exists(name))
            self.assertNotIn("na", self.tre_ranks(name))
            self.assertNotIn("999999", self.tre_targets(name))

    def test_output_format_tsv(self):
        self.run_report(self.make_cfg(output_format="tsv"))
        self.assertEqual(
            self.tre_lines()[0],
            "unclassified\t-\t-\tunclassified\t0\t0\t0\t2\t14.28571",
        )

    def test_output_format_csv(self):
        self.run_report(self.make_cfg(output_format="csv"))
        self.assertEqual(
            self.tre_lines()[0],
            "unclassified,-,-,unclassified,0,0,0,2,14.28571",
        )

    def test_output_format_text(self):
        self.run_report(self.make_cfg(output_format="text"))
        self.assertTrue(self.tre_lines()[0].startswith("unclassified"))
        self.assertIn("\t", self.tre_lines()[0])

    def test_output_format_bioboxes(self):
        self.run_report(self.make_cfg(output_format="bioboxes"))

        lines = self.tre_lines()
        self.assertEqual(lines[0], "@Version:0.10.0")
        self.assertTrue(lines[1].startswith("@SampleID:"))
        self.assertEqual(
            lines[2],
            "@Ranks:domain|phylum|class|order|family|genus|species",
        )
        self.assertTrue(lines[3].startswith("@Taxonomy:"))
        self.assertEqual(lines[4], "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE")
        self.assertNotIn("unclassified", [line.split("\t")[0] for line in lines])
        self.assertNotIn("1", [line.split("\t")[0] for line in lines[5:]])

    def test_multiple_input_files_append_stem(self):
        rep1 = self.write("s1.rep", SIMPLE_REP_TEXT)
        rep2 = self.write("s2.rep", SIMPLE_REP_TEXT)
        result, _ = self.run_report(self.make_cfg(input=[str(rep1), str(rep2)]))

        self.assertTrue(result)
        self.assertTrue(self.exists("outs1.tre"))
        self.assertTrue(self.exists("outs2.tre"))

    def test_default_output_prefix_is_input_prefix(self):
        cfg = self.make_cfg()
        cfg.output_prefix = ""
        result, _ = self.run_report(cfg)

        self.assertTrue(result)
        self.assertTrue(self.exists("fixture.tre"))

    def test_quiet_produces_no_output(self):
        result, stderr = self.run_report(self.make_cfg(quiet=True))

        self.assertTrue(result)
        self.assertEqual(stderr, "")

    def test_quiet_suppresses_empty_report_warning(self):
        empty = self.write(
            "empty.rep", "#total_classified\t0\n#total_unclassified\t0\n"
        )
        result, stderr = self.run_report(
            self.make_cfg(input=str(empty), report_type="matches", quiet=True)
        )

        self.assertTrue(result)
        self.assertEqual(stderr, "")

    def test_names_filter(self):
        self.run_report(self.make_cfg(names=["Bacillus"]))
        self.assertEqual(self.tre_targets(), ["-", "1", "7"])

    def test_taxids_filter(self):
        self.run_report(self.make_cfg(taxids=["9"]))
        self.assertEqual(
            self.tre_targets(), ["-", "1", "9", "10", "11", "12", "13", "14"]
        )

    def test_min_count_filter(self):
        self.run_report(self.make_cfg(min_count=6))
        self.assertEqual(
            self.tre_targets(), ["-", "1", "2", "3", "4", "5", "6", "7", "8"]
        )

    def test_top_percentile_filter(self):
        self.run_report(self.make_cfg(top_percentile=0.3))
        self.assertEqual(
            self.tre_targets(), ["-", "1", "2", "3", "4", "5", "6", "7", "8"]
        )

    def test_no_valid_input_returns_false(self):
        cfg = self.make_cfg(input=[str(self.dir / "missing.rep")], quiet=False)
        result, stderr = self.run_report(cfg)

        self.assertFalse(result)
        self.assertIn("No valid input files found", stderr)

    def test_input_folder_with_extension(self):
        folder = self.dir / "reports"
        folder.mkdir()
        (folder / "a.rep").write_text(SIMPLE_REP_TEXT)
        (folder / "b.rep").write_text(SIMPLE_REP_TEXT)
        (folder / "ignore.txt").write_text("not a report")

        result, _ = self.run_report(
            self.make_cfg(input=str(folder), input_extension="rep")
        )

        self.assertTrue(result)
        self.assertTrue(self.exists("outa.tre"))
        self.assertTrue(self.exists("outb.tre"))


if __name__ == "__main__":
    unittest.main()
