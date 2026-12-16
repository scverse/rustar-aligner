"""Run with python3 test/test_parity_compare.py. No samtools or test data needed."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from parity_compare import record_reports


class CompareRecords(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.a, self.b = root / "input a", root / "input b"
        tool = root / "samtools"
        tool.write_text("""#!/bin/sh
[ "$1" = view ] || exit 2
cat "$2" || exit 3
if [ -f "$2.fail" ]; then
    echo "read failed" >&2
    exit 7
fi
""")
        tool.chmod(0o755)
        path = patch.dict(os.environ, PATH=str(root) + os.pathsep + os.environ["PATH"])
        path.start()
        self.addCleanup(path.stop)

    def test_reordering_and_duplicate_counts(self):
        self.a.write_text("a\t0\tx\nb\t0\ty\na\t0\tx\n")
        self.b.write_text("b\t0\ty\na\t0\tx\na\t0\tx")
        self.assertEqual(list(record_reports(self.a, self.b)),
                         ["records 3/3, identical 3; reads 2, differing 0"])
        self.b.write_text("b\t0\ty\na\t0\tx\nb\t0\ty\n")
        self.assertEqual(list(record_reports(self.a, self.b)),
                         ["records 3/3, identical 2; reads 2, differing 2 (e.g. a, b)"])

    def test_missing_names_and_sorted_examples(self):
        self.a.write_text("z\t0\tx\nc\t0\ty\n")
        self.b.write_text("b\t0\tx\na\t0\ty\na\t0\ty\n")
        self.assertEqual(list(record_reports(self.a, self.b)),
                         ["records 2/3, identical 0; reads 4, differing 4 (e.g. a, b, c)"])

    def test_empty_input(self):
        self.a.write_text("")
        self.b.write_text("a\t0\tx\na\t0\tx\n")
        self.assertEqual(list(record_reports(self.a, self.b)),
                         ["records 0/2, identical 0; reads 1, differing 1 (e.g. a)"])
        self.assertEqual(list(record_reports(self.b, self.a)),
                         ["records 2/0, identical 0; reads 1, differing 1 (e.g. a)"])

    def test_long_line_across_blocks(self):
        row = "a\t0\t" + "x" * (128 * 1024)
        self.a.write_text(row + "\r\nb\t0\ty")
        self.b.write_text("b\t0\ty\n" + row + "\n")
        self.assertEqual(list(record_reports(self.a, self.b)),
                         ["records 2/2, identical 2; reads 2, differing 0"])

    def test_both_reports_read_each_file_once(self):
        self.a.write_text("a\t0\tx\na\t0\tx\na\t256\tx\nb\t0\tx\nc\t0\tx\t1\n")
        self.b.write_text("a\t256\tx\na\t256\tx\na\t256\tx\nb\t257\tx\nc\t0\tx\t2\nd\t0\tx\n")
        with patch("subprocess.Popen", wraps=subprocess.Popen) as popen:
            reports = list(record_reports(self.a, self.b, include_masked=True))
        self.assertEqual(popen.call_count, 2)
        self.assertEqual(reports, [
            "records 5/6, identical 1; reads 4, differing 4 (e.g. a, b, c)",
            "records 5/6, identical 3; reads 4, differing 3 (e.g. b, c, d)",
        ])

    def test_invalid_flag_on_matching_rows(self):
        self.a.write_text("a\tbad\tx\n")
        self.b.write_text("a\tbad\tx\n")
        reports = record_reports(self.a, self.b, include_masked=True)
        self.assertEqual(next(reports), "records 1/1, identical 1; reads 1, differing 0")
        with self.assertRaises(ValueError):
            next(reports)

    def test_partial_output_is_an_error(self):
        for path in (self.a, self.b):
            path.write_text("a\t0\tx\n")
        for path in (self.a, self.b):
            marker = path.with_suffix(".fail")
            marker.touch()
            with self.assertRaises(subprocess.CalledProcessError) as error:
                list(record_reports(self.a, self.b))
            self.assertEqual(error.exception.returncode, 7)
            self.assertIn("read failed", error.exception.stderr)
            marker.unlink()

        self.b.write_text("a\t0\tx\nb\t")
        self.b.with_suffix(".fail").touch()
        with self.assertRaises(subprocess.CalledProcessError) as error:
            list(record_reports(self.a, self.b, include_masked=True))
        self.assertEqual(error.exception.returncode, 7)


if __name__ == "__main__":
    unittest.main()
