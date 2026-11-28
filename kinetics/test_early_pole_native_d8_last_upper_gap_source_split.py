from hashlib import sha256
from inspect import signature
from pathlib import Path
import unittest

import early_pole_native_d8_last_upper_gap_plan as original
import early_pole_native_d8_last_upper_gap_older_plan as older


class ExactReplayCustody(unittest.TestCase):
    def test_canonical_worker_is_frozen_but_older_reader_exports_rows(self):
        digest=sha256(Path(original.__file__).read_bytes()).hexdigest()
        self.assertEqual(digest,'710e5809e1edbb3e7deb6a4ba596a6a4ee5050fe985685c839108227276815a0')
        self.assertNotIn('selected_rows_sink',signature(original.older).parameters)
        self.assertIn('selected_rows_sink',signature(older.older).parameters)
        self.assertEqual(original.SPAN,older.SPAN)
        self.assertEqual(original.LAST_810_PLAN_SHA,older.LAST_810_PLAN_SHA)
        self.assertEqual(original.UPPER_OLD_SHA,older.UPPER_OLD_SHA)


if __name__=='__main__':
    unittest.main()
