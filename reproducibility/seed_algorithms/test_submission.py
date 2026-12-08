"""Archive-provenance regression fixtures; no scientific outcomes generated.

AI assistance: Codex added these fixtures for review R1. Frozen offset fixtures
remain unchanged; these test only optional source-control metadata.
"""
from pathlib import Path
from subprocess import CompletedProcess
import unittest
from unittest.mock import patch

from exploratory_offsets import source_control_metadata


class ArchiveProvenanceTests(unittest.TestCase):
    @patch("exploratory_offsets.subprocess.run", side_effect=FileNotFoundError)
    def test_missing_git_does_not_invent_commit(self, run):
        result = source_control_metadata(Path.cwd())
        self.assertIsNone(result["git_commit"])
        self.assertIsNone(result["git_status"])
        self.assertEqual(result["git_provenance"]["status"], "unavailable")

    @patch("exploratory_offsets.subprocess.run")
    def test_unrelated_parent_repository_is_not_project_provenance(self, run):
        root = Path.cwd()
        run.return_value = CompletedProcess([], 0, str(root.parent) + "\n", "")
        result = source_control_metadata(root)
        self.assertIsNone(result["git_commit"])
        self.assertIn("enclosing", result["git_provenance"]["reason"])
        self.assertEqual(run.call_count, 1)

    @patch("exploratory_offsets.subprocess.run")
    def test_matching_checkout_records_observed_metadata(self, run):
        root = Path.cwd()
        run.side_effect = [CompletedProcess([], 0, str(root) + "\n", ""),
                           CompletedProcess([], 0, "observed-commit\n", ""),
                           CompletedProcess([], 0, " M file.py\n", "")]
        result = source_control_metadata(root)
        self.assertEqual(result["git_commit"], "observed-commit")
        self.assertEqual(result["git_status"], " M file.py\n")
        self.assertEqual(result["git_provenance"]["status"], "available")


if __name__ == "__main__":
    unittest.main()
