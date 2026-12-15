import json
import shutil
import tempfile
import unittest
from pathlib import Path

from candidate_qtl.route_d import predictions, project, run


class RouteDTests(unittest.TestCase):
    def setUp(self):
        self.hits = [{"id": "PTHR1:SF1", "rank": 1, "score": 3.0}]
        self.payload = dict(model="Gene-Pheno-V2", families=False, hits=self.hits)

    def test_reverse_check_and_ties(self):
        families = {"m": "PTHR1:SF1", "other": "PTHR1:SF2"}
        forward = {"m": (42, {"a", "b", "c", "d"})}
        reverse = {"a": (4, {"m", "other"}), "b": (7, {"m"}), "c": (8, {"other"})}
        rows = project(self.hits, families, forward, reverse, 1)
        self.assertEqual([row[:2] for row in rows], [(1.5, "a"), (1.5, "b")])

    def test_grouped_duplicate_and_nonfinite_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "input.json"
            for update in (dict(families=True), dict(hits=self.hits + [dict(self.hits[0], rank=2)]),
                           dict(hits=[dict(self.hits[0], score=float("nan"))])):
                path.write_text(json.dumps({**self.payload, **update}), encoding="utf-8")
                with self.assertRaises(ValueError):
                    predictions(path)

    @unittest.skipUnless(shutil.which("blastp") and shutil.which("makeblastdb"), "BLAST+ not installed")
    def test_offline_projection(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            seq = "MARTKQTARKSTGGKAPRKQLATKAARKSAPATGGVKKPHRYRPGTVALREIRRYQKSTELLIRKLPFQRLVREIAQDFKTDLRFQSSAVMALQEACEAYLVGLFEDTNLCAIHAKRVTIMPKDIQLARRIRGERA"
            (root / "p").write_text(json.dumps(self.payload), encoding="utf-8")
            (root / "i").write_text(f">gene1\n{seq}\n", encoding="utf-8")
            (root / "r").write_text(f">sp|P12345|protein\n{seq}\n", encoding="utf-8")
            (root / "t").write_text("x\tP12345\ty\tPTHR1:SF1\n", encoding="utf-8")
            args = [root / n for n in ("p", "i", "r", "t", "out")]
            manifest = run(*args)
            self.assertEqual(manifest["ranked_genes"], 1)
            self.assertEqual(manifest["claim_scope"], "review_ranking_only")
            self.assertEqual(len(manifest["inputs_sha256"]), 4)
            with self.assertRaises(FileExistsError):
                run(*args)

    def test_agent_handoff_and_replay(self):
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "p").write_text(json.dumps(self.payload), encoding="utf-8")
            (root / "i").write_text(">gene1\nMAVKLL\n", encoding="utf-8")
            (root / "r").write_text(">B\nMLASLQ\n", encoding="utf-8")
            (root / "t").write_text("x\tA\tx\tPTHR1:SF1\nx\tB\ty\tPTHR1:SF2\n", encoding="utf-8")
            args = [root / n for n in ("p", "i", "r", "t")]
            m = run(*args, root / "first")
            self.assertEqual((m["sequence_requests"], m["shortfall"]), (1, 20))
            self.assertIn("no_sequence", (root / "first/route_d_sequence_requests.tsv").read_text())
            (root / "extra").write_text(">A\nMAVKLL\n", encoding="utf-8")
            (root / "mapping").write_text("homology_id\taccession\tsource\nPTHR1:SF1\tA\tfixture\n",
                                          encoding="utf-8")
            with patch("candidate_qtl.route_d.best_hits",
                       side_effect=[{"A": (40, {"gene1"})}, {"gene1": (40, {"A"})}]):
                m = run(*args, root / "replay", top_k=1, resolved_tsv=root / "mapping",
                        resolved_fasta=root / "extra")
            self.assertEqual((m["ranked_genes"], m["sequence_requests"], m["shortfall"]), (1, 0, 0))
