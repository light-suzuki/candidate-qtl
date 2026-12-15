# Route D · optional plant candidate review

Start with [Gene-Pheno V2 on Hugging Face](https://huggingface.co/models?search=Gene-Pheno-V2). Model distribution is pending a source license review. The discovery link is a search, not a published checkpoint. Existing local exports can be used now.
The model runs separately on CPU. This repository contains no weights. The ordinary A/C workflow
and optional B are unchanged. Route D does not assign evidence tiers or admit genes to Wet.

## Ask a research agent

> Run Route D for delayed flowering under long days in my target species and QTL interval.
> Use the assembly and proteins in my project. Return about 20 distinct candidate genes,
> explain the matching evidence, recover missing public proteins where possible and
> list the cases you could not check.

The agent should confirm species, assembly and coordinates, then use an existing interval
FASTA or extract overlapping genes from the matching annotation and select the longest
translated isoform for each. Check IDs against that assembly. Choose an appropriate
reference proteome with PANTHER assignments and record species and release. If a needed
input cannot be identified, ask for that input. Run the commands below, complete the
recovery loop and explain the final shortlist and limitations in the user's language.

## Run

Install candidate-qtl and NCBI BLAST+ (blastp and makeblastdb on PATH).
Download the V2 model folder, review the included code and check SHA256SUMS.
From that folder, install its requirements and export the projection ranking.

~~~sh
python -m pip install -r requirements.txt
python rank.py "Plants flower later under long days" --route-d -k 2000 --output predictions.json
candidate-qtl route-d --predictions-json predictions.json \
  --interval-fasta interval.faa --reference-fasta reference.faa \
  --panther PTHR19.0_reference --out-dir run-01 --threads 4
~~~

- Supply the translated proteins of the QTL interval, one representative protein per gene.
  Use the exact gene ID as the first FASTA token. Keep different copies separate.
- Supply a reference proteome and matching PANTHER 19 classification table. Column 2
  is the accession, column 4 the subfamily. Reference FASTA IDs may be accessions or
  UniProt sp|accession|name or tr|accession|name headers. Use plain text files.
- The model ranks trained IDs with fusion and reserves GO-only slots by raw cosine.
  Keep the emitted order. Family-only summaries lose members and are rejected.
- This public implementation uses one classified reference proteome. It does not
  select among multiple species or download sequences automatically. It searches
  members against interval proteins, retaining best bitscore ties at E-value <= 1e-5
  and >= 50% interval protein coverage. A reverse search checks the best classified
  reference group. Missing references can reduce coverage.
- The scan stops at 20 distinct genes by default, retaining all tied copies in the
  last group, or when the exported ranking ends. Ranking uses average tie positions.
  Increase the export depth if needed. Do not pad a short list with unrelated genes.

## Sequence recovery by a research agent

Read route_d_sequence_requests.tsv even when the first pass found 20 genes. Higher
ranked missing IDs may change the shortlist. Resolve in model_rank order.

1. For no_sequence, look up the listed accessions in a local protein cache or UniProt.
   For no_accession, verify the model ID, organism and member using a curated record.
   Use only public identifiers in lookups. Do not send unpublished traits or sequences.
2. Keep ambiguous identities unresolved. Do not assign a candidate by name similarity.
   Save verified proteins to resolved.faa and record a tab-separated resolved.tsv with
   headers homology_id, accession, source. Provide the exact model ID, the FASTA accession
   and a stable record URL or versioned source for each row.
3. Rerun the same command with a fresh output directory and both additional flags
   --resolved-tsv resolved.tsv --resolved-fasta resolved.faa. Supply cumulative records.
   The added members participate in both BLAST searches. Review changes from rank one.
   Repeat until the shortlist is filled and earlier gaps reviewed, or no more verified
   sequences can be obtained. Report unresolved IDs and shortfall. Do not infer absence.

Inspect route_d_ranked.tsv, route_d_scan.tsv and route_d_manifest.json. The manifest
fingerprints the supplied files. Store input versions and BLAST+ version with each run.
