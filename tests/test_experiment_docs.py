"""检查固定 LP 成绩登记、索引和 README 数字的一致性。"""

import json
from pathlib import Path
import runpy
import unittest


CHECK = runpy.run_path(str(Path(__file__).resolve().parents[1] / "scripts/check_experiment_docs.py"))
PAGE = "knowledge/experiments/2026-12-13-自主LP迭代记录.md"
BASE = "knowledge/experiments/data/example"
PRIMARY = BASE + "/evidence/public"
REVERSE = BASE + "/evidence/public-confirmation"


class PublicScores(unittest.TestCase):
    def setUp(self):
        self.index = "[固定单线程公开对照（第 300 轮）](2026-12-13-自主LP迭代记录.md#r300)"
        self.root = "\n## 做到了什么\n[第 300 轮记录](" + PAGE + "#r300)\n"
        self.rows = "| 轮次 | 方向 | 证据 |\n| --- | --- | --- |\n| [300](#r300) | 测量 | "
        self.files = {}
        self.add_batch("首批", PRIMARY, "full_lp_primary")

    def add_batch(self, name, path, stage):
        self.rows += f"[固定单线程{name}数据]({path.removeprefix('knowledge/experiments/')}/summary.json) |"
        self.root += (f"| {name}达标 | 182/182 | 182/182 | 181/182 | 182/182 |\n"
                      f"| {name}端到端 | 100.000 | 101.000 | 102.000 | 103.000 |\n"
                      f"| {name}求解与验算 | 80.000 | 81.000 | 82.000 | 83.000 |\n")
        arms = {arm: dict(runs=182, quality=181 if arm == "candidate" else 182,
                          wall_sgm10_seconds=(100 + i) / 1000, numerical_sgm10_seconds=(80 + i) / 1000)
                for i, arm in enumerate(("baseline", "stock", "candidate", "highs"))}
        self.files[path + "/summary.json"] = json.dumps(dict(round=300, stage=stage, threads=1,
                                                            sgm_shift_seconds=10, arms=arms))
        self.files[path + "/replay-proof.json"] = json.dumps(dict(round=300, fully_identical=True))

    def read(self, path):
        return self.rows if path == PAGE else self.files[path]

    def exists(self, path):
        return path == PAGE or path in self.files

    def errors(self):
        problems = []
        evidence = {300: {BASE + "/manifest.json", BASE + "/evidence/closeout.json"}}
        CHECK["check_public_scores"](self, {PAGE: (300, 300)}, self.root, self.index, evidence, problems)
        return problems

    def test_reported_failures_and_reversed_batch(self):
        self.assertEqual(self.errors(), [])
        self.add_batch("反序", REVERSE, "full_lp_confirmation")
        self.assertEqual(self.errors(), [])
        self.root = self.root.replace("反序端到端", "首批端到端")
        self.assertTrue(self.errors())

    def test_nested_score_section_ends_at_next_peer(self):
        self.add_batch("反序", REVERSE, "full_lp_confirmation")
        header = "\n## 做到了什么\n"
        self.root = self.root.replace(header, header + "### 末批\n\n### 四组对照\n")
        self.root += "\n## 历史记录\n| 反序达标 | 其他数据 |\n"
        self.assertEqual(self.errors(), [])
        self.root = self.root.replace("181/182", "182/182")
        self.assertTrue(self.errors())

    def test_missing_registration(self):
        self.rows = ""
        self.assertTrue(self.errors())

    def test_missing_confirmation(self):
        old = self.rows
        self.add_batch("反序", REVERSE, "full_lp_confirmation")
        self.rows = old
        self.assertTrue(self.errors())

    def test_changed_results_and_references(self):
        original = self.root
        for token in ("181/182", "101.000", "83.000", "#r300", "首批求解与验算"):
            with self.subTest(token=token):
                self.root = original.replace(token, "错误")
                self.assertTrue(self.errors())
        self.root = original
        self.index = ""
        self.assertTrue(self.errors())

    def test_diagnostic_and_legacy_without_links(self):
        self.rows = ""
        self.files[PRIMARY + "/summary.json"] = json.dumps(dict(stage="full_lp_diagnostic"))
        self.assertEqual(self.errors(), [])
        self.files.clear()
        self.assertEqual(self.errors(), [])


if __name__ == "__main__":
    unittest.main()
