import io
import unittest

from primalscheme3.core.progress_tracker import ProgressManager, ProgressTracker


class TestProgressTracker(unittest.TestCase):
    def test_manual_update_does_not_double_count(self):
        pm = ProgressManager()
        pt = ProgressTracker(
            pm,
            "Creating output files",
            [1, 2, 3],
            "file creation",
            file=io.StringIO(),
        )
        pt.manual_update(n=1, update=True)
        pt.manual_update(n=2, update=True)
        pt.manual_update(n=3, update=True)
        self.assertEqual(pt.n, 3)

    def test_subclass_without_super_init_can_signal(self):
        events: list[tuple[str | None, str | None, int | None, int | None]] = []

        class CustomPM(ProgressManager):
            def __init__(self):
                pass

            def signal(self):
                events.append((self.chrom(), self.process(), self.n(), self.total()))

        pm = CustomPM()
        pm.signal()
        self.assertEqual(events, [(None, None, None, None)])


if __name__ == "__main__":
    unittest.main()
