"""Unit tests for the unified-diff applier in pestifer.util.patch."""
import difflib
import unittest

from pestifer.util.patch import apply_unified_diff


def _diff(old: str, new: str, n: int = 3) -> str:
    return ''.join(difflib.unified_diff(old.splitlines(keepends=True),
                                        new.splitlines(keepends=True),
                                        fromfile='a', tofile='b', n=n))


OLD = ''.join(f'line {i}\n' for i in range(1, 41))
# an early hunk adds three lines, so every later hunk starts at a different line number in the
# new file than in the old one
NEW = (OLD.replace('line 3\n', 'line 3\nadded a\nadded b\nadded c\n')
          .replace('line 30\n', 'line 30 changed\n'))


class TestApplyUnifiedDiff(unittest.TestCase):

    def test_forward(self):
        self.assertEqual(apply_unified_diff(OLD, _diff(OLD, NEW)), NEW)

    def test_reverse_anchors_hunks_in_the_new_file(self):
        """``reverse=True`` patches the NEW file back to the old one, so its hunks sit at the
        new-file line numbers.  They were anchored on the old-file numbers, so any hunk after an
        insertion or deletion landed on the wrong lines."""
        self.assertEqual(apply_unified_diff(NEW, _diff(OLD, NEW), reverse=True), OLD)

    def test_pure_insertion_hunks(self):
        """With no context a pure insertion is ``@@ -3,0 +4,3 @@``: start 3, count 0, meaning
        'after line 3'.  Anchoring it at start - 1 put the text one line early."""
        d = _diff(OLD, NEW, n=0)
        self.assertIn('@@ -3,0 +4,3 @@', d)
        self.assertEqual(apply_unified_diff(OLD, d), NEW)
        self.assertEqual(apply_unified_diff(NEW, d, reverse=True), OLD)

    def test_a_crlf_file_takes_a_patch_read_with_universal_newlines(self):
        """CHARMM's toppar_all36_lipid_inositol.str has CRLF line endings, and pestifer reads a
        patch file in text mode, which turns every CRLF into LF.  Matching lines with their
        endings, no patch to that file could ever apply.  Lines now match without them, and an
        added line takes the file's own ending, so the patched file stays CRLF throughout."""
        crlf_old, crlf_new = OLD.replace('\n', '\r\n'), NEW.replace('\n', '\r\n')
        self.assertEqual(apply_unified_diff(crlf_old, _diff(OLD, NEW)), crlf_new)
        self.assertEqual(apply_unified_diff(crlf_new, _diff(OLD, NEW), reverse=True), crlf_old)

    def test_a_mismatch_is_still_a_mismatch(self):
        from pestifer.util.patch import PatchApplyError
        with self.assertRaises(PatchApplyError):
            apply_unified_diff(OLD.replace('line 30\n', 'line 30 \n'), _diff(OLD, NEW))


if __name__ == '__main__':
    unittest.main()
