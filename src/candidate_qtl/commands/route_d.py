"""Optional offline Gene-Pheno V2 projection."""
from ._shared import add_json_flag


def register(p):
    parser = p.add_parser("route-d", help="Review Gene-Pheno V2 candidates in an interval")
    parser.add_argument("--predictions-json", required=True, help="Ungrouped rank.py --output JSON")
    parser.add_argument("--interval-fasta", required=True, help="One protein per interval gene, gene ID first")
    parser.add_argument("--reference-fasta", required=True, help="Reference proteome with UniProt accessions")
    parser.add_argument("--panther", required=True, help="PANTHER 19 classification for that reference")
    parser.add_argument("--out-dir", required=True, help="New directory for ranking and provenance")
    parser.add_argument("--top-k", type=int, default=20, help="Target shortlist length, retaining boundary ties")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--resolved-tsv", help="Agent-resolved homology_id, accession and source TSV")
    parser.add_argument("--resolved-fasta", help="Protein sequences for the resolved accessions")
    add_json_flag(parser)


def execute(args):
    from ..route_d import run
    return run(args.predictions_json, args.interval_fasta, args.reference_fasta, args.panther,
               args.out_dir, args.top_k, args.threads, args.resolved_tsv, args.resolved_fasta)


HANDLERS = {"route-d": execute}
