"""Smoke test: every dashboard page renders without an exception (Streamlit AppTest)."""
import sys
import unittest
from pathlib import Path

from streamlit.testing.v1 import AppTest

APP = str(Path(__file__).resolve().parents[1] / "dashboard" / "app.py")
PAGES = ["Overview", "Sequences", "Conservation explorer", "Phylogeny", "Structures", "Statistics", "Methods & limits"]


class DashboardTests(unittest.TestCase):
    def test_all_pages_render(self):
        for page in PAGES:
            with self.subTest(page=page):
                at = AppTest.from_file(APP, default_timeout=120).run()
                at.sidebar.radio[0].set_value(page).run()
                self.assertFalse(at.exception, f"{page}: {[e.value for e in at.exception]}")


if __name__ == "__main__":
    unittest.main()
