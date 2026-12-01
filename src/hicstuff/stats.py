#!/usr/bin/env python3

import json
import os
import re
from os.path import basename, splitext


def _search(pattern, lines):
    """First match of a regular expression in a list of lines, or None."""
    for line in lines:
        match = re.search(pattern, line)
        if match is not None:
            return match
    return None


#: The lines of a pipeline's log that hold the number of sequenced pairs: when
#: counting the input reads, before digesting them at ligation sites (cutsite
#: mode), or by iterative alignment.
_READ_PAIRS = (
    r"(\d+) reads found in each (?:fastq|bam) file",
    r"Number of pairs before digestion: (\d+)",
    r"(\d+) reads to parse",
)

#: The numbers of a pipeline's log, as log_numbers names them.
LOG_NUMBERS = (
    "reads",
    "mapped_reads",
    "read_pairs",
    "mapped_pairs",
    "small_contig_pairs",
    "filtered_pairs",
    "loops",
    "uncuts",
    "weirds",
    "pcr_duplicates",
)


def log_numbers(log_file):
    """The numbers of a pipeline's log, as hicstuff stats reads them, each
    None where the log holds none: a step the run did not take.

    Parameters
    ----------
    log_file : str
        Path to hicstuff log file.

    Returns
    -------
    dict
        The numbers of LOG_NUMBERS: reads, the reads as aligned (single ends;
        after digestion at ligation sites in cutsite mode), and mapped_reads,
        those mapped with the minimum quality; read_pairs, the pairs counted
        before the alignment (None with --skip-count); mapped_pairs, the pairs
        with both reads mapped; small_contig_pairs, those with a mate on a
        contig shorter than the minimum size; filtered_pairs, the pairs that
        filtering discarded (-f), as loops, uncuts and weirds; pcr_duplicates,
        those that the removal of PCR duplicates discarded (-D).
    """
    with open(log_file) as file:
        log_lines = [line.rstrip() for line in file]
    numbers = dict.fromkeys(LOG_NUMBERS)

    mapping = _search(r"mapped with Q >= \d+ \((\d+)/(\d+)\)", log_lines)
    if mapping is not None:
        numbers["mapped_reads"], numbers["reads"] = int(mapping[1]), int(mapping[2])

    for pattern in _READ_PAIRS:
        count = _search(pattern, log_lines)
        if count is not None:
            numbers["read_pairs"] = int(count[1])
            break

    mapped_pairs = [s for s in log_lines if re.search("pairs successfully mapped", s)]
    if mapped_pairs:
        tot_pairs = re.sub(".*INFO :: ", "", mapped_pairs[0])
        tot_pairs = re.sub(" pairs successfully.*", "", tot_pairs)
        numbers["mapped_pairs"] = int(float(tot_pairs))

    small_contigs = _search(r"(\d+) pairs with a mate on a contig shorter than", log_lines)
    if small_contigs is not None:
        numbers["small_contig_pairs"] = int(small_contigs[1])

    filtered_pairs = [s for s in log_lines if re.search("pairs discarded:", s)]
    if filtered_pairs:
        filtered_pairs = filtered_pairs[0]
        loops_pairs = re.sub(".*Loops: ", "", filtered_pairs)
        loops_pairs = re.sub(", Uncuts:.*", "", loops_pairs)
        uncuts_pairs = re.sub(".*Uncuts: ", "", filtered_pairs)
        uncuts_pairs = re.sub(", Weirds:.*", "", uncuts_pairs)
        abnormal_pairs = re.sub(".*Weirds: ", "", filtered_pairs)
        filtered_pairs = re.sub(".*INFO :: ", "", filtered_pairs)
        filtered_pairs = re.sub(" pairs discarded.*", "", filtered_pairs)
        numbers["filtered_pairs"] = int(float(filtered_pairs))
        numbers["loops"] = int(float(loops_pairs))
        numbers["uncuts"] = int(float(uncuts_pairs))
        numbers["weirds"] = int(float(abnormal_pairs))

    pcr_pairs = [s for s in log_lines if re.search("PCR duplicates have been filtered", s)]
    if pcr_pairs:
        pcr_pairs = re.sub(r".*have been filtered out \(", "", pcr_pairs[0])
        pcr_pairs = re.sub(r"/.*", "", pcr_pairs)
        numbers["pcr_duplicates"] = int(float(pcr_pairs))
    return numbers


def get_pipeline_stats(log_file):
    """Get stats after pipeline execution.

    Parameters
    ----------
    log_file : str
        Path to hicstuff log file.

    Returns
    -------
    list:
        A single list containing stats about hicstuff pipeline execution:
        - Number of sequenced pairs from fastqs
        - Number (% of total reads) of unmapped reads
        - Number (% of total reads) of mapped reads
        - Number (% of total reads) of pairs
        - Number (% of total pairs) of pairs on contigs shorter than the
          minimum size
        - Number (% of total pairs) of filtered pairs
            - Number (% of total pairs) of loops
            - Number (% of total pairs) of uncuts
            - Number (% of total pairs) of abnormal (-- and ++)
        - Number (% of total pairs) of deduplicated pairs [Number (% of total pairs) of PCR duplicates]
        - From all pairs used in contact matrix:
            - Number (% of matrix) of cis pairs
            - Number (% of matrix) of trans pairs
            - Trans ratio
    """

    numbers = log_numbers(log_file)

    # 1. Number (% of total) of (un)mapped reads, as aligned (after digestion
    # at ligation sites in cutsite mode)
    if numbers["mapped_reads"] is None:
        raise IndexError(f"No read mapping statistics found in {log_file}.")
    tot_mapped, tot_reads = numbers["mapped_reads"], numbers["reads"]
    tot_unmapped = tot_reads - tot_mapped

    # 2. Number of sequenced pairs. Without a count of the input reads
    # (--skip-count), half the aligned reads.
    fastq_pairs = numbers["read_pairs"]
    if fastq_pairs is None:
        fastq_pairs = tot_reads // 2

    # 3. Number (% of total) of pairs
    tot_pairs = numbers["mapped_pairs"]
    if tot_pairs is None:
        raise IndexError(f"No mapped pairs found in {log_file}.")

    # 4.-6. Pairs on contigs shorter than the minimum size, filtered pairs and
    # PCR duplicates: none removed by a step the run did not take
    small_pairs = numbers["small_contig_pairs"] or 0
    filtered_pairs = numbers["filtered_pairs"] or 0
    loops_pairs = numbers["loops"] or 0
    uncuts_pairs = numbers["uncuts"] or 0
    abnormal_pairs = numbers["weirds"] or 0
    pcr_pairs = numbers["pcr_duplicates"] or 0

    # 7. Number (%) of final pairs
    removed_pairs = small_pairs + filtered_pairs + pcr_pairs
    final_pairs = tot_pairs - removed_pairs

    # 8. Final stats
    stats = {
        "Sample": re.sub(".hicstuff.*", "", basename(log_file)),
        "Total read pairs": fastq_pairs,
        "Mapped reads": tot_mapped,
        "Unmapped reads": tot_unmapped,
        "Recovered contacts": tot_pairs,
        "Final contacts": final_pairs,
        "Removed contacts": removed_pairs,
        "Small contigs": small_pairs,
        "Filtered out": filtered_pairs,
        "Loops": loops_pairs,
        "Uncuts": uncuts_pairs,
        "Weirds": abnormal_pairs,
        "PCR duplicates": pcr_pairs,
    }

    return stats


def write_pipeline_stats(stats, out_file):
    prefix = stats["Sample"]
    fastq_pairs = stats["Total read pairs"]
    tot_mapped = stats["Mapped reads"]
    tot_unmapped = stats["Unmapped reads"]
    tot_pairs = stats["Recovered contacts"]
    final_pairs = stats["Final contacts"]
    removed_pairs = stats["Removed contacts"]
    # Stats saved by earlier hicstuff versions have no such entry
    small_pairs = stats.get("Small contigs", 0)
    filtered_pairs = stats["Filtered out"]
    loops_pairs = stats["Loops"]
    uncuts_pairs = stats["Uncuts"]
    abnormal_pairs = stats["Weirds"]
    pcr_pairs = stats["PCR duplicates"]
    pct_pairs = round(tot_pairs / fastq_pairs * 100, 2) if fastq_pairs > 0 else 0.0
    # Reads as aligned: more than twice the read pairs in cutsite mode
    tot_reads = tot_mapped + tot_unmapped
    pct_mapped = round(tot_mapped / tot_reads * 100, 2) if tot_reads > 0 else 0.0
    pct_unmapped = round(tot_unmapped / tot_reads * 100, 2) if tot_reads > 0 else 0.0
    pct_small = round(small_pairs / tot_pairs * 100, 2) if tot_pairs > 0 else 0.0
    pct_filtered = round(filtered_pairs / tot_pairs * 100, 2) if tot_pairs > 0 else 0.0
    pct_loops_pairs = round(loops_pairs / tot_pairs * 100, 2) if tot_pairs > 0 else 0.0
    pct_uncuts_pairs = round(uncuts_pairs / tot_pairs * 100, 2) if tot_pairs > 0 else 0.0
    pct_abnormal_pairs = round(abnormal_pairs / tot_pairs * 100, 2) if tot_pairs > 0 else 0.0
    pct_pcr = round(pcr_pairs / tot_pairs * 100, 2) if tot_pairs > 0 else 0.0
    pct_removed = round(removed_pairs / tot_pairs * 100, 2) if tot_pairs > 0 else 0.0
    pct_final = round(final_pairs / tot_pairs * 100, 2) if tot_pairs > 0 else 0.0

    # Open the log file and read its contents
    _, file_extension = splitext(out_file)
    if file_extension == ".json":
        with open(out_file, "w") as json_file:
            json.dump(stats, json_file, indent=4)
    else:
        with open(out_file, "w") as stats_file:
            stats_file.write(f"Sample:             {prefix}\n")
            stats_file.write("Total read pairs:   {reads}\n".format(reads=f"{fastq_pairs:,}"))
            stats_file.write(
                "Mapped reads:       {tot_mapped} ({pct_mapped}%  of all reads)\n".format(
                    tot_mapped=f"{tot_mapped:,}", pct_mapped=pct_mapped
                )
            )
            stats_file.write(
                "Unmapped reads:     {tot_unmapped} ({pct_unmapped}%  of all reads)\n".format(
                    tot_unmapped=f"{tot_unmapped:,}", pct_unmapped=pct_unmapped
                )
            )
            stats_file.write(
                "Recovered contacts: {tot_pairs} ({pct_pairs}%  of all read pairs)\n".format(
                    tot_pairs=f"{tot_pairs:,}", pct_pairs=pct_pairs
                )
            )
            stats_file.write(
                "Removed contacts:   {removed_pairs} ({pct_removed}% of all contacts)\n".format(
                    removed_pairs=f"{removed_pairs:,}", pct_removed=pct_removed
                )
            )
            stats_file.write(
                "  Small contigs:    {small_pairs} ({pct_small}% of all contacts)\n".format(
                    small_pairs=f"{small_pairs:,}", pct_small=pct_small
                )
            )
            stats_file.write(
                "  Filtered out:     {filtered_pairs} ({pct_filtered}% of all contacts)\n".format(
                    filtered_pairs=f"{filtered_pairs:,}", pct_filtered=pct_filtered
                )
            )
            stats_file.write(
                "    Loops:          {loops_pairs} ({pct_loops_pairs}% of all contacts)\n".format(
                    loops_pairs=f"{loops_pairs:,}", pct_loops_pairs=pct_loops_pairs
                )
            )
            stats_file.write(
                "    Uncuts:         {uncuts_pairs} ({pct_uncuts_pairs}% of all contacts)\n".format(
                    uncuts_pairs=f"{uncuts_pairs:,}", pct_uncuts_pairs=pct_uncuts_pairs
                )
            )
            stats_file.write(
                "    Weirds:         {abnormal_pairs} ({pct_abnormal_pairs}% of all contacts)\n".format(
                    abnormal_pairs=f"{abnormal_pairs:,}",
                    pct_abnormal_pairs=pct_abnormal_pairs,
                )
            )
            stats_file.write(
                "  PCR duplicates:   {pcr_pairs} ({pct_pcr}% of all contacts)\n".format(
                    pcr_pairs=f"{pcr_pairs:,}", pct_pcr=pct_pcr
                )
            )
            stats_file.write(
                "Final contacts:     {final_pairs} ({pct_final}% of all contacts)\n".format(
                    final_pairs=f"{final_pairs:,}", pct_final=pct_final
                )
            )


def print_pipeline_stats(stats):
    tmp = "." + stats["Sample"] + ".txt"
    write_pipeline_stats(stats, tmp)
    with open(tmp) as file:
        lines = [line for line in file]
        print("".join(lines))
    os.unlink(tmp)
