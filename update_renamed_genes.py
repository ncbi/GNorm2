#!/usr/bin/env python3
"""Add current NCBI Gene symbols to a GNorm2 dictionary for genes renamed since it was built.

A gene counts as renamed when a name the dictionary marks as official ("*") is now only a
synonym in NCBI's gene_info file, and the current symbol does not lead to the gene. Official
symbols that are missing without that evidence are reported and left alone: many are ordinary
words or ambiguous short names (INS, AR, MAX) that look as if they were left out on purpose.

Usage:
  python update_renamed_genes.py --dictionary Dictionary --gene-info Homo_sapiens.gene_info.gz \
      --output Dictionary.updated [--tax-id 9606] [--min-length 4] [--dry-run]

gene_info files: https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/
Writes PT_Gene.<tax-id>.txt, PT_Gene.txt (when present) and renamed_genes.<tax-id>.tsv to the
output folder. The input dictionary is never changed. Uses only the Python standard library.
"""
import argparse
import gzip
import os
import re
import sys
from collections import Counter, defaultdict

ID = re.compile(r"(\*?)(\d+)(-\d+)?")


def tokens(name):
    """Split a name exactly as PrefixTree.MentionMatch does."""
    name = re.sub(r"[^a-z0-9]+", "", name.lower())
    return tuple(re.findall(r"[0-9]+|[a-z]+", name))


def species_ids(concept, tax_id):
    """[(starred, gene id, "-homologene" or "")] for one species in a concept string."""
    for part in concept.split("|"):
        tax, _, ids = part.partition(":")
        if tax == tax_id:
            return [(bool(s), g, h or "") for s, g, h in ID.findall(ids)]
    return []


def read_tree(path):
    """Yield (location, token, concept) from a PT_*.txt prefix tree; parents precede children."""
    with open(path, encoding="utf-8", newline="\n") as f:
        for line in f:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) >= 2:
                yield fields[0], fields[1], fields[2] if len(fields) > 2 else ""


def read_gene_info(path, tax_id):
    """{gene id: (symbol, [synonyms])} from an NCBI gene_info file."""
    genes = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as f:
        for line in f:
            r = line.rstrip("\n").split("\t")
            if r[0] == tax_id and r[2] != "NEWENTRY":
                genes[r[1]] = (r[2], [] if r[4] == "-" else r[4].split("|"))
    return genes


def find_renamed(tree_path, genes, tax_id, min_length):
    """Decide what to do with every gene whose current symbol does not lead to it."""
    path_of, ids_at, official, suffix = {}, defaultdict(set), defaultdict(set), {}
    for loc, token, concept in read_tree(tree_path):
        path = path_of.get(loc.rpartition("-")[0], ()) + (token,)
        path_of[loc] = path
        for starred, gene, homologene in species_ids(concept, tax_id):
            ids_at[path].add(gene)
            suffix[gene] = homologene or suffix.get(gene, "")
            if starred:
                official[gene].add(path)
    claims = Counter(tokens(symbol) for symbol, _ in genes.values())
    synonym_of = defaultdict(set)
    for gene, (_, synonyms) in genes.items():
        for s in synonyms:
            synonym_of[tokens(s)].add(gene)
    rows = []
    for gene, (symbol, synonyms) in genes.items():
        key = tokens(symbol)
        if gene not in suffix or not key or gene in ids_at.get(key, ()):
            continue  # gene newer than the dictionary, or already found by its symbol
        old = [s for s in synonyms if tokens(s) in official[gene]]
        others = ids_at.get(key, set()) | (synonym_of[key] - {gene})
        if not old:
            action = "skip: no evidence of a rename"
        elif re.fullmatch(r"LOC\d+", symbol):
            action = "skip: placeholder symbol"
        elif others:
            action = "review: name also used for gene " + ",".join(sorted(others, key=int))
        elif claims[key] > 1:
            action = "review: several genes share this name"
        elif len("".join(key)) < min_length:
            action = "review: short name"
        else:
            action = "add"
        rows.append((gene, symbol, "|".join(old), action, key, gene + suffix[gene]))
    return rows


def update_tree(src, dst, additions, tax_id):
    """Copy a prefix tree, adding {token path: "geneid-homologene"} as official names."""
    wanted = {key[:i] for key in additions for i in range(1, len(key) + 1)}
    loc_of, children, path_at = {(): ""}, defaultdict(int), {"": ()}
    merged = 0
    with open(src, encoding="utf-8", newline="\n") as fin, \
            open(dst, "w", encoding="utf-8", newline="\n") as fout:
        last = "\n"
        for line in fin:
            last = line
            loc, _, rest = line.partition("\t")
            parent, _, index = loc.rpartition("-")
            if parent in path_at and rest:
                children[parent] = max(children[parent], int(index))
                fields = rest.rstrip("\r\n").split("\t")
                path = path_at[parent] + (fields[0],)
                if path in wanted and path not in loc_of:
                    loc_of[path], path_at[loc] = loc, path
                    if path in additions:
                        concept = fields[1] if len(fields) > 1 else ""
                        new = f"{tax_id}:*{additions[path]}"
                        line = f"{loc}\t{fields[0]}\t{concept + '|' + new if concept else new}\n"
                        merged += 1
            fout.write(line)
        if not last.endswith("\n"):
            fout.write("\n")
        for key in sorted(additions):
            for i in range(1, len(key) + 1):
                path = key[:i]
                if path in loc_of:
                    continue
                parent = loc_of[path[:-1]]
                children[parent] += 1
                loc = f"{parent}-{children[parent]}" if parent else str(children[parent])
                loc_of[path] = loc
                concept = f"\t{tax_id}:*{additions[path]}" if path in additions else ""
                fout.write(f"{loc}\t{path[-1]}{concept}\n")
    return merged


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dictionary", required=True)
    p.add_argument("--gene-info", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--tax-id", default="9606")
    p.add_argument("--min-length", type=int, default=4, help="shorter new names are only reported")
    p.add_argument("--dry-run", action="store_true", help="write the report only")
    a = p.parse_args()
    if os.path.abspath(a.output) == os.path.abspath(a.dictionary):
        sys.exit("--output must differ from --dictionary")
    species = f"PT_Gene.{a.tax_id}.txt"
    if not os.path.exists(os.path.join(a.dictionary, species)):
        sys.exit(f"{species} not found in {a.dictionary}")
    os.makedirs(a.output, exist_ok=True)

    genes = read_gene_info(a.gene_info, a.tax_id)
    rows = find_renamed(os.path.join(a.dictionary, species), genes, a.tax_id, a.min_length)
    with open(os.path.join(a.output, f"renamed_genes.{a.tax_id}.tsv"), "w", encoding="utf-8") as f:
        f.write("gene_id\tcurrent_symbol\told_official_name\taction\n")
        for r in sorted(rows, key=lambda r: (r[3], int(r[0]))):
            f.write("\t".join(r[:4]) + "\n")
    for action, n in Counter(r[3].split(" also")[0] for r in rows).most_common():
        print(f"{n:6}  {action}")
    if a.dry_run:
        return
    additions = {r[4]: r[5] for r in rows if r[3] == "add"}
    for name in (species, "PT_Gene.txt"):
        src = os.path.join(a.dictionary, name)
        if os.path.exists(src):
            merged = update_tree(src, os.path.join(a.output, name), additions, a.tax_id)
            print(f"{name}: {len(additions)} names added ({merged} onto existing entries)")


if __name__ == "__main__":
    main()
