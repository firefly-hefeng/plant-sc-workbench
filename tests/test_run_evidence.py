"""Check source drift at the archive boundary used by the scientific worker."""
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from backend.run_evidence import archive_implementation, file_id, implementation_identities


class ImplementationArchiveTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.backend = self.root / "backend"
        self.backend.mkdir()
        self.source = self.backend / "worker.py"
        self.source.write_bytes(b"before\n")
        self.initial = implementation_identities(self.root)
        self.archive = self.root / "archive"

    def test_archives_checked_source_bytes(self):
        archive_implementation(self.root, self.archive, self.initial)
        archived = file_id(self.archive / "worker.py")
        self.assertEqual(archived["sha256"], self.initial[0]["sha256"])

    def test_rejects_new_source_file_added_during_run(self):
        (self.backend / "new.py").write_bytes(b"new\n")
        with self.assertRaisesRegex(RuntimeError, "组件版本发生变化"):
            archive_implementation(self.root, self.archive, self.initial)
        self.assertFalse(self.archive.exists())

    def test_rejects_change_between_verification_and_copy(self):
        def changed_copy(src, dest):
            src.write_bytes(b"after\n")
            shutil.copy2(src, dest)

        with patch("backend.run_evidence.copy2", side_effect=changed_copy):
            with self.assertRaisesRegex(RuntimeError, "组件版本发生变化"):
                archive_implementation(self.root, self.archive, self.initial)
