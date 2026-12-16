import pathlib
from math import ceil
from copy import deepcopy
from ganon.util import validate_input_files
from ganon.util import print_log
from ganon.tax_util import parse_genome_size_from_tax

from multitax import CustomTx


def report(cfg):
    print_log("Generating report(s)", cfg.quiet)
    print_log("", cfg.quiet)

    # Find and validate report files
    rep_files = validate_input_files(cfg.input, cfg.input_extension, cfg.quiet)

    if not rep_files:
        print_log("ERROR: No valid input files found", cfg.quiet)
        return False

    # Parse .tax files and genome sizes
    tax, genome_sizes = parse_tax(cfg.db_prefix)

    # Set default ranks and define fixed and grouped
    default_ranks = [tax.root_name] + cfg.choices_default_ranks
    fixed_ranks, grouped_ranks = define_ranks(default_ranks, cfg.ranks, tax.root_rank)

    # Validate if ranks can be grouped at the same level
    if grouped_ranks and not validate_grouped_ranks(grouped_ranks, tax):
        print_log(
            " - ERROR: grouped ranks share one or more parent nodes and cannot be grouped at the same level",
            cfg.quiet,
        )
        return False

    # Parse report file
    for rep_file in rep_files:
        tre_output_prefix = define_tre_output(
            rep_file, cfg.output_prefix, len(rep_files)
        )
        reports, counts = parse_rep(rep_file, cfg.normalize)

        # Check if there are orphan nodes and add to tax
        rep_tax, orphan_nodes = check_orphan_nodes(
            reports, tax, cfg.no_orphan, cfg.quiet
        )

        # Pre-build lineages for performance
        rep_tax.build_lineages()

        # If skipping/keeping hierarchies, remove skipped assignments from reports
        if cfg.skip_hierarchy or cfg.keep_hierarchy:
            remove_hierarchy(
                reports, counts, cfg.skip_hierarchy, cfg.keep_hierarchy, cfg.quiet
            )

        split_reports = {}
        if cfg.split_hierarchy:
            for h in reports:
                if h not in cfg.skip_hierarchy:
                    tre_output_file = tre_output_prefix + "." + h + ".tre"
                    split_reports[h] = (reports[h], tre_output_file)
        else:
            tre_output_file = tre_output_prefix + ".tre"
            split_reports[""] = (merge_reports(reports), tre_output_file)

        for h, (report, tre_output_file) in split_reports.items():
            if not check_valid_counts(cfg, h, counts, tre_output_file):
                continue

            total, tree_cum_counts, tree_cum_perc = build_report_tree(
                cfg, report, counts, rep_tax, genome_sizes
            )

            tree_cum_counts = filter_report(
                cfg,
                rep_tax,
                tree_cum_counts,
                tree_cum_perc,
                fixed_ranks,
                default_ranks,
                orphan_nodes,
            )

            report_lines, rank_stats = generate_report_lines(
                cfg,
                report,
                total,
                rep_tax,
                tree_cum_counts,
                tree_cum_perc,
                counts,
                fixed_ranks,
                grouped_ranks,
                tre_output_file,
            )

            print_report(cfg, report_lines, tre_output_file)

            if rank_stats:
                print_stats(rank_stats, total, cfg.quiet)

            print_log(
                " - "
                + str(len(tree_cum_counts))
                + " entries reported (--report-type "
                + cfg.report_type
                + ")",
                cfg.quiet,
            )
            print_log(" - report saved to " + tre_output_file, cfg.quiet)

        print_log("", cfg.quiet)

    return True


def check_valid_counts(cfg, h, counts, tre_output_file):
    if (
        cfg.report_type == "matches" and counts[h if h else "total"]["matches"] == 0
    ) or (
        cfg.report_type != "matches"
        and counts[h if h else "total"]["reads"] + counts["total"]["unclassified"] == 0
    ):
        print_log(
            f"WARNING: no valid assignments to report, creating empty report [{tre_output_file}]",
            cfg.quiet,
        )
        # Delete file if exists and creates an empty one
        tre_path = pathlib.Path(tre_output_file)
        if tre_path.is_file():
            tre_path.unlink()
        tre_path.touch()
        return False
    return True


def parse_tax(db_prefix):
    tax_files = []
    for prefix in db_prefix:
        if prefix.endswith(".tax"):
            tax_files.append(prefix)
        else:
            tax_files.append(prefix + ".tax")

    tax_args = {
        "undefined_node": "",
        "undefined_rank": "na",
        "undefined_name": "",
        "root_node": "1",
        "root_name": "root",
        "root_rank": "root",
    }
    tax = CustomTx(files=tax_files, cols=["node", "parent", "rank", "name"], **tax_args)
    genome_sizes = parse_genome_size_from_tax(tax_files)

    return tax, genome_sizes


def parse_rep(rep_file, normalize):
    counts = {}
    reports = {}
    total_direct_matches = 0
    with open(rep_file, "r") as rep_file:
        for line in rep_file:
            fields = line.rstrip().split("\t")
            if fields[0] == "#total_classified":
                classified_reads = int(fields[1])
            elif fields[0] == "#total_unclassified":
                unclassified_reads = int(fields[1]) if not normalize else 0
            else:
                hierarchy_name = fields[0]
                target = fields[1]
                direct_matches = int(fields[2])
                unique_reads = int(fields[3])
                lca_reads = int(fields[4])

                if hierarchy_name not in reports:
                    reports[hierarchy_name] = {}
                    counts[hierarchy_name] = {"matches": 0, "reads": 0}

                # entries should be unique by hiearchy_name
                if target not in reports[hierarchy_name]:
                    reports[hierarchy_name][target] = {
                        "direct_matches": 0,
                        "unique_reads": 0,
                        "lca_reads": 0,
                    }

                reports[hierarchy_name][target]["direct_matches"] += direct_matches
                reports[hierarchy_name][target]["unique_reads"] += unique_reads
                reports[hierarchy_name][target]["lca_reads"] += lca_reads

                counts[hierarchy_name]["matches"] += direct_matches
                # sum up classified reads for the hiearchy
                counts[hierarchy_name]["reads"] += unique_reads + lca_reads

                total_direct_matches += direct_matches

    counts["total"] = {
        "matches": total_direct_matches,
        "reads": classified_reads,
        "unclassified": unclassified_reads,
    }

    return reports, counts


def validate_grouped_ranks(grouped_ranks, tax):
    for group in grouped_ranks:
        if len(group) > 1:
            group_nodes = []
            for rk in group:
                lin_nodes = set()
                for node in tax.nodes_rank(rk):
                    lin_nodes.update(set(tax.lineage(node)))
                lin_nodes.discard(tax.root_node)
                group_nodes.append(lin_nodes)

            # If there are any repeated node among groups
            if len(set.union(*group_nodes)) < sum(len(s) for s in group_nodes):
                return False
    return True


def define_ranks(default_ranks, user_ranks, root_rank):

    grouped_ranks = []
    # define fixed_ranks or leave it empty for all
    # grouped ranks are an auxiliary data structure used only when printing
    if user_ranks and user_ranks[0] == "all":
        fixed_ranks = []
    else:
        if not user_ranks or user_ranks == [""]:
            fixed_ranks = default_ranks
        else:
            fixed_ranks = [root_rank]
            if any(["," in r for r in user_ranks]):
                grouped_ranks = [[root_rank]]
                for r in user_ranks:
                    split_ranks_group = r.split(",")
                    fixed_ranks.extend(split_ranks_group)
                    grouped_ranks.append(split_ranks_group)
            else:
                fixed_ranks += user_ranks

    return fixed_ranks, grouped_ranks


def define_tre_output(rep_file, output_prefix, n_rep_files):
    rep_file_path = pathlib.Path(rep_file)
    rep_file_prefix = str(pathlib.Path(rep_file_path.parent, rep_file_path.stem))
    if output_prefix:
        if n_rep_files == 1:
            return output_prefix
        else:
            return output_prefix + str(rep_file_path.stem)
    else:
        return rep_file_prefix


def check_orphan_nodes(reports, tax, no_orphan, quiet):

    orphan_nodes = set()
    # Add orphan nodes to taxonomy
    for rep in reports.values():
        for node in rep.keys():
            if tax.latest(node) == tax.undefined_node:
                orphan_nodes.add(node)

    if orphan_nodes:
        # Copy tax for this report and add orphan(s)
        new_tax = deepcopy(tax)
        for onode in orphan_nodes:
            new_tax.add(onode, new_tax.root_node)
        new_tax.check_consistency()

        if not no_orphan:
            print_log(
                " - WARNING: "
                + str(len(orphan_nodes))
                + " not found in the taxonomy -> a .tax file may be missing from --db-prefix."
                + f"\n   Orphan nodes are reported with '{tax.undefined_rank}' rank with '{tax.root_name}' as a direct parent node. "
                + f"\n   Too show them, use '{tax.undefined_rank}' in --ranks or set --ranks all. Too ommit them, use --no-orphan",
                quiet,
            )
        return new_tax, orphan_nodes

    return tax, orphan_nodes


def build_report_tree(cfg, report, counts, tax, genome_sizes):

    # Define totals based on report_type
    if cfg.report_type == "matches":
        total = counts["total"]["matches"]
    else:
        total = counts["total"]["reads"] + counts["total"]["unclassified"]

    # Count data from report into a final count per target, depending on report type
    target_counts = count_targets(report, cfg.report_type)

    # Cummulatively sum leaf counts to its lineage parents
    tree_cum_counts = cummulative_sum_tree(target_counts, tax)

    if cfg.report_type == "abundance":
        # Correct counts based on estimated genome sizes
        # returns tree_cum_counts with corrected FRACTION of counts and
        # use it to calculate the abundances percentages
        # still reports original counts in (tree_cum_counts) report
        corr_tree_cum_counts = correct_genome_size(
            target_counts, genome_sizes, tax, cfg.ranks_abundance, cfg.quiet
        )
        tree_cum_perc = cummulative_perc_tree(corr_tree_cum_counts, total)
    else:
        # Simple percentage calculation
        tree_cum_perc = cummulative_perc_tree(tree_cum_counts, total)

    return total, tree_cum_counts, tree_cum_perc


def generate_report_lines(
    cfg,
    report,
    total,
    tax,
    tree_cum_counts,
    tree_cum_perc,
    counts,
    fixed_ranks,
    grouped_ranks,
    tre_output_file,
):
    report_lines = []

    # If fixed ranks are given (empty = all), initialize to always show even without values
    rank_stats = {}
    for rank in fixed_ranks:
        rank_stats[rank] = {"unique": 0, "shared": 0, "children": 0, "total": 0}

    # Bioboxes headers
    if cfg.output_format == "bioboxes":
        report_lines.append(["@Version:0.10.0"])
        report_lines.append(["@SampleID:" + tre_output_file])
        if grouped_ranks:
            report_lines.append(
                ["@Ranks:" + "|".join([",".join(gr) for gr in grouped_ranks[1:]])]
            )
        else:
            report_lines.append(["@Ranks:" + "|".join(fixed_ranks[1:])])
        report_lines.append(["@Taxonomy:" + ",".join(tax.sources)])
        report_lines.append(["@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE"])
    elif cfg.report_type != "matches" and not cfg.normalize:
        # Unclassified line
        report_lines.append(
            [
                "unclassified",
                "-",
                "-",
                "unclassified",
                "0",
                "0",
                "0",
                str(counts["total"]["unclassified"]),
                str("%.5f" % ((counts["total"]["unclassified"] / total) * 100)),
            ]
        )

    # sort entries based on report or user-defined
    # sorted_nodes = ["1", "1224", ...]
    sorted_nodes = sort_report(
        tree_cum_counts, tree_cum_perc, cfg.sort, fixed_ranks, tax, report
    )

    for node in sorted_nodes:
        cum_count = tree_cum_counts[node]
        cum_p = tree_cum_perc[node] * 100
        unique = 0
        shared = 0
        children = cum_count
        if node in report:
            unique = report[node]["unique_reads"]
            if cfg.report_type == "matches":
                shared = report[node]["direct_matches"] - report[node]["unique_reads"]
            else:
                shared = report[node]["lca_reads"]

        children = children - unique - shared
        rank = tax.rank(node)

        if fixed_ranks:
            # Change fixed ranks based on groups, keeping fixed number of ranks
            if grouped_ranks:
                fixed_ranks = []
                ranks_lin = tax.rank_lineage(node)
                for group in grouped_ranks:
                    if len(group) == 1:
                        fixed_ranks.append(group[0])
                    else:
                        found_rank = tax.undefined_rank
                        for grank in group:
                            if grank in ranks_lin:
                                found_rank = grank
                                break
                        # Add found rank to fixed ranks, otherwise add undefined to print an empty entry ||
                        fixed_ranks.append(found_rank)

            rank_idx = fixed_ranks.index(rank)
            lineage = tax.lineage(node, ranks=fixed_ranks[: rank_idx + 1])
        else:  # all
            lineage = tax.lineage(node)

        if cfg.output_format == "bioboxes":
            # Do not report root
            if node == tax.root_node:
                continue
            # Get name lineage
            if fixed_ranks:
                rank_idx = fixed_ranks.index(rank)
                name_lineage = tax.name_lineage(node, ranks=fixed_ranks[: rank_idx + 1])
            else:
                name_lineage = tax.name_lineage(node)

            report_lines.append(
                [
                    node,
                    rank,
                    "|".join(lineage[1:]),  # ignore root
                    "|".join(name_lineage[1:]),  # ignore root
                    str("%g" % cum_p),
                ]
            )
        else:
            report_lines.append(
                [
                    rank,
                    node,
                    "|".join(lineage),
                    tax.name(node),
                    str(unique),
                    str(shared),
                    str(children),
                    str(cum_count),
                    str("%.5f" % cum_p),
                ]
            )

        if rank not in rank_stats:
            rank_stats[rank] = {"unique": 0, "shared": 0, "children": 0, "total": 0}

        rank_stats[rank]["unique"] += unique
        rank_stats[rank]["shared"] += shared
        rank_stats[rank]["children"] += children
        rank_stats[rank]["total"] += cum_count

    return report_lines, rank_stats


def merge_reports(reports):
    if len(reports) == 1:
        return list(reports.values())[0]
    else:
        merged_rep = {}
        for hierarchy_name, report in reports.items():
            for target, rep in report.items():
                if target not in merged_rep:
                    merged_rep[target] = {
                        "unique_reads": 0,
                        "lca_reads": 0,
                        "direct_matches": 0,
                    }
                merged_rep[target]["unique_reads"] += rep["unique_reads"]
                merged_rep[target]["lca_reads"] += rep["lca_reads"]
                merged_rep[target]["direct_matches"] += rep["direct_matches"]
        return merged_rep


def count_targets(report, report_type):
    res = {}
    for target, v in report.items():
        count = 0
        if report_type == "matches":
            count = v["direct_matches"]
        else:
            count = v["unique_reads"] + v["lca_reads"]
        if count == 0:
            continue
        res[target] = count

    return res


def correct_genome_size(target_counts, genome_sizes, tax, ranks_abundance, quiet):
    """
    Correct read counts with valid genome sizes, normalizing by total counts.
    Targets with genome size == 1 will not be corrected and reported as normal abundance.
    Normalization values changes for different report since relative abundance is compositional.
    Optionally, abundances can be restricted by specific ranks.
    Returns not-rounded counts scaled to total_counts (float).
    """

    root_gs_cnt = 0
    ranks_abundance_set = (
        set(ranks_abundance) if "all" not in ranks_abundance else set()
    )
    target_gs = {}
    uncorrected = set()

    for target in target_counts:
        # If genome size of target is 1 and ranks_abundance not necessary or valid for this rank
        if (
            not ranks_abundance_set or tax.rank(target) in ranks_abundance_set
        ) and genome_sizes.get(target, 1) <= 1:
            uncorrected.add(target)
            continue

        # Closest ancestor with a valid size among allowed ranks
        # Loop in the lineage to make sure to retrieve ranks in the correct order
        for node in reversed(tax.lineage(target)):
            if ranks_abundance_set and tax.rank(node) not in ranks_abundance_set:
                continue
            gs = genome_sizes.get(node, 1)
            if gs > 1:
                target_gs[target] = gs
                if node == tax.root_node and target != tax.root_node:
                    root_gs_cnt += 1
                break

        # No valid allowed ancestor: root fallback, or uncorrected if root is 1
        if target not in target_gs:
            gs = genome_sizes.get(tax.root_node, 1)
            if gs > 1:
                target_gs[target] = gs
                root_gs_cnt += 1
            else:
                uncorrected.add(target)

    if uncorrected:
        print_log(
            f" - WARNING: {len(uncorrected)} target(s) without genome size (1) not corrected and reported as sequence abundance",
            quiet=quiet,
        )

    if root_gs_cnt:
        print_log(
            f" - WARNING: {root_gs_cnt} target(s) were corrected with the root node genome size ({genome_sizes.get(tax.root_node, 1)})",
            quiet=quiet,
        )

    # normalized only over corrected targets
    corrected_total_count = sum(target_counts[t] for t in target_gs)
    corrected_total_ratio = sum(target_counts[t] / target_gs[t] for t in target_gs)
    corr_counts = {}
    for target, gs in target_gs.items():
        corr_counts[target] = (
            corrected_total_count
            * ((target_counts[target] / gs) / corrected_total_ratio)
            if corrected_total_ratio
            else target_counts[target]
        )
    # Add uncorrected targets as their original value
    for target in uncorrected:
        corr_counts[target] = target_counts[target]

    return cummulative_sum_tree(corr_counts, tax)


def cummulative_sum_tree(target_count, tax):
    """
    Iterate over the taxonomic tree and sum the values of a dict cummulatively {node: value}
    """
    cum_counts = {}
    for target, count in target_count.items():
        # Cummulative sum of all nodes up to root
        for t in tax.lineage(target):
            if t not in cum_counts:
                cum_counts[t] = 0
            cum_counts[t] += count
    return cum_counts


def cummulative_perc_tree(tree_cum_counts, total):
    """
    Calculate percentage based on total counts on the tree
    """
    tree_cum_perc = {}
    for node, cum_count in tree_cum_counts.items():
        tree_cum_perc[node] = cum_count / total

    return tree_cum_perc


def filter_report(
    cfg, tax, tree_cum_counts, tree_cum_perc, fixed_ranks, default_ranks, orphan_nodes
):
    """
    filter with fixed ranks and user parameters (names, taxid)
    """
    filtered_cum_counts = {}

    filter_counts_msg = {}
    filter_counts_msg["orphan"] = {"count": 0, "msg": "orphan entries ignored"}
    filter_counts_msg["ranks"] = {
        "count": 0,
        "msg": "entries ignored not in --ranks ["
        + (",".join(fixed_ranks[1:]) if fixed_ranks else "")
        + "]",
    }
    filter_counts_msg["percentile"] = {
        "count": 0,
        "msg": "entries ignored with --top-percentile " + str(cfg.top_percentile),
    }
    filter_counts_msg["min_count"] = {
        "count": 0,
        "msg": "entries ignored with --min-count " + str(cfg.min_count),
    }
    filter_counts_msg["max_count"] = {
        "count": 0,
        "msg": "entries ignored with --max-count " + str(cfg.max_count),
    }
    filter_counts_msg["taxids"] = {
        "count": 0,
        "msg": "entries ignored with --taxids [" + ",".join(cfg.taxids) + "]",
    }
    filter_counts_msg["names"] = {
        "count": 0,
        "msg": "entries ignored not in --names [" + ",".join(cfg.names) + "]",
    }
    filter_counts_msg["names_with"] = {
        "count": 0,
        "msg": "entries ignored not in --names-with [" + ",".join(cfg.names_with) + "]",
    }

    rank_cutoff_percentile = {}
    # Detect cut-off for top percentile
    if cfg.top_percentile:
        rank_perc = {r: [] for r in default_ranks}
        # Sorted percentages/abundance by rank (only default)
        for node, perc in sorted(
            tree_cum_perc.items(), key=lambda x: x[1], reverse=True
        ):
            rank = tax.rank(node)
            if rank in default_ranks:
                rank_perc[rank].append(perc)

        # Define threhsold for percentile
        for rank, perc_list in rank_perc.items():
            top = ceil(cfg.top_percentile * len(perc_list))
            if top < len(perc_list):
                rank_cutoff_percentile[rank] = perc_list[top]

    txids_to_keep, txids_to_skip = set(), set()
    for t in cfg.taxids:
        if t.startswith("^"):
            txids_to_skip.add(t[1:])
        else:
            txids_to_keep.add(t)

    for node, cum_count in tree_cum_counts.items():
        rank = tax.rank(node)
        # always keep root
        if node == tax.root_node:
            filtered_cum_counts[node] = cum_count
            continue

        # Skip orphan nodes
        if node in orphan_nodes and cfg.no_orphan:
            filter_counts_msg["orphan"]["count"] += 1
            continue

        # skip if not in fixed ranks
        if fixed_ranks and rank not in fixed_ranks:
            filter_counts_msg["ranks"]["count"] += 1
            continue

        # Filter by top percentile (if rank_cutoff_percentile is populated)
        if (
            rank in rank_cutoff_percentile
            and tree_cum_perc[node] <= rank_cutoff_percentile[rank]
        ):
            filter_counts_msg["percentile"]["count"] += 1
            continue

        # Filter by value
        if cfg.min_count:
            if cfg.min_count > 1 and cum_count < cfg.min_count:
                filter_counts_msg["min_count"]["count"] += 1
                continue
            elif cfg.min_count < 1 and tree_cum_perc[node] < cfg.min_count:
                filter_counts_msg["min_count"]["count"] += 1
                continue

        if cfg.max_count:
            if cfg.max_count > 1 and cum_count > cfg.max_count:
                filter_counts_msg["max_count"]["count"] += 1
                continue
            elif cfg.max_count < 1 and tree_cum_perc[node] > cfg.max_count:
                filter_counts_msg["max_count"]["count"] += 1
                continue

        if txids_to_keep or txids_to_skip:
            lin = tax.lineage(node)
            if txids_to_keep and not any(t in txids_to_keep for t in lin):
                filter_counts_msg["taxids"]["count"] += 1
                continue

            if txids_to_skip and any(t in txids_to_skip for t in lin):
                filter_counts_msg["taxids"]["count"] += 1
                continue

        if cfg.names and tax.name(node) not in cfg.names:
            filter_counts_msg["names"]["count"] += 1
            continue

        if cfg.names_with and not any(n in tax.name(node) for n in cfg.names_with):
            filter_counts_msg["names_with"]["count"] += 1
            continue

        filtered_cum_counts[node] = cum_count

    for f in filter_counts_msg.keys():
        if filter_counts_msg[f]["count"] > 0:
            print_log(
                " - "
                + str(filter_counts_msg[f]["count"])
                + " "
                + filter_counts_msg[f]["msg"],
                quiet=cfg.quiet,
            )

    return filtered_cum_counts


def sort_report(filtered_cum_counts, tree_cum_perc, sort, fixed_ranks, tax, report):
    # Always keep root at the top
    # Sort report entries, return sorted keys of the dict
    if not sort:  # not user-defined, use defaults
        if not fixed_ranks:
            sorted_nodes = sorted(filtered_cum_counts, key=lambda k: tax.lineage(k))
        else:
            # Add undefined node to fixed ranks in case of reporting
            sort_fixed_ranks = fixed_ranks + [tax.undefined_rank]
            sorted_nodes = sorted(
                filtered_cum_counts,
                key=lambda k: (sort_fixed_ranks.index(tax.rank(k)), -tree_cum_perc[k]),
                reverse=False,
            )
    else:  # user-defined
        if sort == "lineage":
            sorted_nodes = sorted(filtered_cum_counts, key=lambda k: tax.lineage(k))
        elif sort == "rank":
            # if sorting by rank showing all ranks
            # order of the ranks is not known, sort them alphabetically
            if not fixed_ranks:
                sorted_nodes = sorted(
                    filtered_cum_counts,
                    key=lambda k: (tax.rank(k), -tree_cum_perc[k]),
                    reverse=False,
                )
            else:
                # Add undefined node to fixed ranks in case of reporting
                sort_fixed_ranks = fixed_ranks + [tax.undefined_rank]
                sorted_nodes = sorted(
                    filtered_cum_counts,
                    key=lambda k: (
                        sort_fixed_ranks.index(tax.rank(k)),
                        -tree_cum_perc[k],
                    ),
                    reverse=False,
                )
        elif sort == "unique":
            sorted_nodes = sorted(
                filtered_cum_counts,
                key=lambda k: (
                    -report[k]["unique_reads"] if k in report else 0,
                    -tree_cum_perc[k],
                ),
                reverse=False,
            )
        elif sort == "count":
            sorted_nodes = sorted(
                filtered_cum_counts,
                key=lambda k: -filtered_cum_counts[k],
                reverse=False,
            )

    # Move root to the front to print always first first
    if sorted_nodes:
        sorted_nodes.insert(0, sorted_nodes.pop(sorted_nodes.index("1")))

    return sorted_nodes


def remove_hierarchy(reports, counts, skip, keep, quiet):
    """
    Remove hiearchical levels and account all matches to root node
    """
    for hierarchy_name in list(reports.keys()):
        # Skiped report
        if hierarchy_name in skip or (keep and hierarchy_name not in keep):
            del reports[hierarchy_name]
            print_log(
                " - skipped "
                + str(counts[hierarchy_name]["reads"])
                + " reads with "
                + str(counts[hierarchy_name]["matches"])
                + " matches for "
                + hierarchy_name,
                quiet,
            )


def print_report(cfg, report_lines, tre_output_file):
    with open(tre_output_file, "w") as tre_file:
        if cfg.output_format in ["bioboxes", "tsv", "csv"]:
            for line in report_lines:
                print(
                    *line,
                    file=tre_file,
                    sep="," if cfg.output_format == "csv" else "\t",
                )
        elif cfg.output_format == "text":
            # Check max width for each col
            max_width = [0] * len(report_lines[0]) if report_lines else 10
            for row in report_lines:
                for i, w in enumerate(max_width):
                    lin = len(row[i])
                    if lin > w:
                        max_width[i] = lin
            # apply format when printing with max_width
            for row in report_lines:
                print(
                    "\t".join(
                        [
                            "{0: <{width}}".format(field, width=max_width[i])
                            for i, field in enumerate(row)
                        ]
                    ),
                    file=tre_file,
                )


def print_stats(rank_stats, total, quiet):
    # Print stats
    offset_len = 3
    max_width_rank = max([len(r) for r in rank_stats])
    max_width_n = 10
    for i, (rank, stats) in enumerate(rank_stats.items()):
        if i == 0:
            print_log(" " * offset_len, end="", quiet=quiet)
            print_log(" " * max_width_rank, end=" ", quiet=quiet)
            for s in stats:
                print_log(
                    "{0: <{width}}".format(s, width=max_width_n), end=" ", quiet=quiet
                )
            print_log("", quiet=quiet)

        print_log(" " * offset_len, end="", quiet=quiet)
        print_log(
            "{0: <{width}}".format(rank, width=max_width_rank), end=" ", quiet=quiet
        )

        for v in stats.values():
            print_log(
                "{0: <{width}}".format(
                    "%.4g%%" % ((v / total) * 100), width=max_width_n
                ),
                end=" ",
                quiet=quiet,
            )
        print_log("", quiet=quiet)
