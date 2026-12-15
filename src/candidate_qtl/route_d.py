"""Offline Gene-Pheno projection for review. No candidate admission or evidence promotion."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import SeqIO


def digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def predictions(path):
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    if payload.get("model") != "Gene-Pheno-V2" or payload.get("families") is not False or not payload.get("hits"):
        raise ValueError("Expected Gene-Pheno-V2 ungrouped predictions from rank.py --output")
    seen = set()
    previous = math.inf
    for i, hit in enumerate(payload["hits"], 1):
        name, score = hit["id"], float(hit["score"])
        if (not name.strip() or name in seen or hit["rank"] != i or not math.isfinite(score)
                or score > previous):
            raise ValueError(f"Invalid or duplicated prediction at rank {i}")
        seen.add(name)
        previous = score
    return payload["hits"]


def classify(path):
    table = {}
    with open(path, encoding="utf-8") as stream:
        for line in stream:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4 and ":SF" in fields[3] and fields[1]:
                key, value = fields[1], fields[3]
                if table.setdefault(key, value) != value:
                    raise ValueError(f"Ambiguous PANTHER assignment for {key}")
    if not table:
        raise ValueError("No PANTHER subfamilies in classification table")
    return table


def proteins(path, reference=False):
    seq = {}
    for record in SeqIO.parse(path, "fasta"):
        key = record.id
        if reference and key.startswith(("sp|", "tr|")):
            key = key.split("|")[1]
        if key in seq or not record.seq:
            raise ValueError(f"Duplicate or empty protein {key}")
        seq[key] = str(record.seq).rstrip("*")
    if not seq:
        raise ValueError(f"No proteins in {path}")
    return seq


def best_hits(queries, subjects, work, reverse=False, threads=1):
    """Keep all equal best hits with at least half of the interval protein covered."""
    if not queries:
        return {}
    query, database = work / "queries.fa", work / "subjects.fa"
    db = work / ("ref" if reverse else "interval")
    build = not db.with_suffix(".pin").exists()
    for file, seqs in [(query, queries)] + ([(database, subjects)] if build else []):
        with file.open("w", encoding="utf-8") as stream:
            for key, seq in seqs.items():
                stream.write(f">{key}\n{seq}\n")
    if build:
        subprocess.run(["makeblastdb", "-in", str(database), "-dbtype", "prot", "-out", str(db)],
                   check=True, capture_output=True)
    result = subprocess.run(["blastp", "-query", str(query), "-db", str(db),
                             "-evalue", "1e-5", "-num_threads", str(threads),
                             "-max_target_seqs", str(max(5, len(subjects))),
                             "-outfmt", "6 qseqid sseqid bitscore qlen slen qstart qend sstart send"],
                            check=True, text=True, capture_output=True)
    best = {}
    for line in result.stdout.splitlines():
        q, s, bits, qlen, slen, qs, qe, ss, se = line.split()
        start, end, size = (qs, qe, qlen) if reverse else (ss, se, slen)
        if (abs(int(end) - int(start)) + 1) / int(size) < 0.5:
            continue
        score = float(bits)
        if q not in best or score > best[q][0]:
            best[q] = (score, {s})
        elif score == best[q][0]:
            best[q][1].add(s)
    return best


def project(hits, families, forward, reverse, top_k):
    members = defaultdict(list)
    for member in forward:
        members[families[member]].append(member)
    rows, seen = [], set()
    for hit in hits:
        sf = hit["id"]
        matches = {}
        for member in sorted(members[sf]):
            for gene in forward[member][1]:
                if gene in seen or gene not in reverse:
                    continue
                if sf in {families[x] for x in reverse[gene][1]}:
                    matches.setdefault(gene, member)
        rank = len(rows) + (len(matches) + 1) / 2
        for gene, member in sorted(matches.items()):
            rows.append((rank, gene, hit["rank"], sf, hit["score"], member, forward[member][0]))
            seen.add(gene)
        if len(rows) >= top_k:
            break
    return rows


def supplement(tsv, fasta, ref, families, wanted):
    """Consume an agent-resolved accession table and the corresponding protein FASTA."""
    sequences = proteins(fasta, True)
    with open(tsv, encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            acc, name = row["accession"], row["homology_id"]
            if not row["source"].strip() or name not in wanted or acc not in sequences:
                raise ValueError(f"Unresolved or undocumented sequence {acc}")
            if families.setdefault(acc, name) != name or ref.setdefault(acc, sequences[acc]) != sequences[acc]:
                raise ValueError(f"Conflicting sequence or assignment for {acc}")


def run(predictions_json, interval_fasta, reference_fasta, panther, out_dir, top_k=20, threads=1,
        resolved_tsv=None, resolved_fasta=None):
    if min(top_k, threads) < 1:
        raise ValueError("top-k and threads must be positive")
    if Path(out_dir).exists():
        raise FileExistsError(out_dir)
    if bool(resolved_tsv) != bool(resolved_fasta):
        raise ValueError("Provide both --resolved-tsv and --resolved-fasta")
    hits = predictions(predictions_json)
    genes = proteins(interval_fasta)
    families = classify(panther)
    ref = {k: v for k, v in proteins(reference_fasta, True).items() if k in families}
    wanted = {h["id"] for h in hits}
    inputs = dict(predictions=predictions_json, interval=interval_fasta, reference=reference_fasta, panther=panther)
    if resolved_tsv:
        supplement(resolved_tsv, resolved_fasta, ref, families, wanted)
        inputs.update(resolved_tsv=resolved_tsv, resolved_fasta=resolved_fasta)
    available = defaultdict(list)
    known = defaultdict(list)
    for acc, name in families.items():
        known[name].append(acc)
        if acc in ref:
            available[name].append(acc)
    forward, reverse, checked = {}, {}, set()
    rows = []
    with TemporaryDirectory() as tmp:
        for start in range(0, len(hits), 100):
            block = hits[start:start + 100]
            queries = {acc: ref[acc] for h in block for acc in available[h["id"]]}
            extra = best_hits(queries, genes, Path(tmp), threads=threads)
            forward.update(extra)
            new = {g for _, group in extra.values() for g in group} - checked
            reverse.update(best_hits({k: genes[k] for k in sorted(new)}, ref, Path(tmp), True, threads))
            checked.update(new)
            rows = project(hits[:start + 100], families, forward, reverse, top_k)
            if len(rows) >= top_k:
                break
    scanned = hits[:rows[-1][2]] if len(rows) >= top_k else hits
    requests = [(h["rank"], h["id"], "no_sequence" if known[h["id"]] else "no_accession",
                 ";".join(sorted(known[h["id"]]))) for h in scanned if not available[h["id"]]]
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=False)
    with (out / "route_d_sequence_requests.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["model_rank", "homology_id", "reason", "accessions"])
        writer.writerows(requests)
    with (out / "route_d_scan.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["model_rank", "homology_id", "evidence", "members", "new_genes"])
        for h in scanned:
            writer.writerow([h["rank"], h["id"], h.get("evidence", "phenotype"), len(available[h["id"]]),
                             sum(r[3] == h["id"] for r in rows)])
    ranked = out / "route_d_ranked.tsv"
    with ranked.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["rank", "gene_id", "model_rank", "homology_id", "score", "member", "bitscore", "evidence"])
        for row in rows:
            writer.writerow((*row, hits[row[2]-1].get("evidence", "phenotype")))
    inputs = dict(predictions=predictions_json, interval=interval_fasta, reference=reference_fasta, panther=panther)
    manifest = dict(schema_version="route-d-public-1", claim_scope="review_ranking_only",
                    model="Gene-Pheno-V2", inputs_sha256={k: digest(v) for k, v in inputs.items()},
                    ranked_sha256=digest(ranked), ranked_genes=len(rows), interval_genes=len(genes),
                    reference_members=len(ref), query_members=sum(len(available[h["id"]]) for h in scanned), top_k=top_k,
                    ids_scanned=len(scanned), sequence_requests=len(requests),
                    shortfall=max(0, top_k - len(rows)), needs_sequence_review=bool(requests),
                    model_ids=len(hits), mapped_ids=len(wanted & {families[k] for k in ref}),
                    min_interval_coverage=0.5, evalue=1e-5, check="reference_subfamily")
    (out / "route_d_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest
