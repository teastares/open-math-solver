"""核对实验索引、逐轮记录、变更日志及其直接链接。"""

import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path
import posixpath
import re
import subprocess
import sys
from urllib.parse import unquote, urlsplit


ROOT = Path(__file__).resolve().parents[1]
README = "readme.md"
EXPERIMENTS = "knowledge/experiments/readme.md"
CHANGELOG = "changelog/readme.md"
GOVERNANCE = "knowledge/governance.md"
AGENTS = "AGENTS.md"
CHECKER = "scripts/check_experiment_docs.py"
MAX_EXAMPLES = 10

LINK = re.compile(r"\[([^\]\r\n]*)\]\((?:<([^>\r\n]+)>|([^()\s]+))(?:[ \t]+[\"'][^)\r\n]*[\"'])?\)")
ROUND_RANGE = re.compile(r"第\s*(\d+)(?:\s*[–—至-]\s*(\d+))?\s*轮")
ROUND_HEADING = re.compile(r"^##\s+第\s*([0-9零一二三四五六七八九十百]+)\s*轮", re.M)
ROUND_TABLE = re.compile(r"^\|\s*轮次\s*\|[^\n]*(?:\n\|[^\n]*)*", re.M)
ROUND_ROW = re.compile(
    r'^\|\s*(?:<a (?:name|id)="r\d+"></a>\s*)?'
    r'(?:\[(?P<linked>\d+)\]\(#r(?P<anchor>\d+)\)|(?P<plain>\d+))\s*\|',
    re.M,
)
ANCHOR = re.compile(r"""<a\b[^>]*\b(?:name|id)=["'](r\d+(?:-[\w-]+)?)["']""", re.I)
ROUND_FRAGMENT = re.compile(r"r\d+(?:-[\w-]+)?", re.I)
EXP_DATE = re.compile(r"knowledge/experiments/\d{4}-\d\d-\d\d-[^/]+\.md")
LOG_DATE = re.compile(r"changelog/\d{4}-\d\d-\d\d\.md")
ROUND_EVIDENCE = re.compile(r"knowledge/experiments/data/[^/]+/(?:manifest\.json|evidence/closeout\.json)")
OPEN_TITLE = re.compile(r"(?:（进行中）|\(进行中\))[ \t]*$")
LOG_ROUND_ENTRY = re.compile(
    r'''^<a (?:name|id)=["']r(\d+)["']></a>[ 	]*\n(?:[ \t]*\n)*'''
    r'##[ 	]+第[ 	]*(\d+)[ 	]*轮(?P<title>[^\n]*)\n'
    r'.*?(?=^##[ \t]|^<a[ \t]+(?:name|id)=|\Z)',
    re.M | re.S,
)


class Repository:
    def __init__(self, revision, staged=False):
        self.tree = None
        self.staged = staged
        self.entries = set()
        if revision is None and not staged:
            self.label = "工作区"
            return
        git_dir = ROOT / ".git"
        if git_dir.is_file():
            marker = git_dir.read_text(encoding="utf-8").strip()
            if marker.startswith("gitdir: "):
                git_dir = (ROOT / marker.removeprefix("gitdir: ")).resolve()
        self.git_args = [
            "git", "-c", "core.quotepath=false",
            f"--git-dir={git_dir}", f"--work-tree={ROOT}",
        ]
        if staged:
            self.label = "Git 待提交版本"
            self.blobs = {}
            for entry in self.git("ls-files", "--stage", "-z").rstrip("\0").split("\0"):
                if not entry:
                    continue
                metadata, path = entry.split("\t", 1)
                _, object_id, stage = metadata.split()
                if stage == "0":
                    self.blobs[path] = object_id
            self.entries = set(self.blobs)
            for path in self.blobs:
                parent = posixpath.dirname(path)
                while parent and parent not in self.entries:
                    self.entries.add(parent)
                    parent = posixpath.dirname(parent)
            return
        self.tree = self.git("rev-parse", "--verify", "--end-of-options", revision + "^{tree}").strip()
        self.label = f"Git 版本 {revision}（树 {self.tree[:12]}）"
        self.entries = set(self.git("ls-tree", "-rt", "--name-only", "-z", self.tree).rstrip("\0").split("\0"))

    def git(self, *args):
        result = subprocess.run([*self.git_args, *args], cwd=ROOT, capture_output=True)
        if result.returncode:
            raise ValueError(result.stderr.decode("utf-8", errors="replace").strip())
        return result.stdout.decode("utf-8")

    def exists(self, path):
        return path in self.entries if self.tree or self.staged else (ROOT / path).exists()

    @cache
    def read(self, path):
        if self.staged:
            text = self.git("cat-file", "blob", self.blobs[path])
        elif self.tree:
            text = self.git("show", f"{self.tree}:{path}")
        else:
            return (ROOT / path).read_text(encoding="utf-8-sig")
        return text.removeprefix("\ufeff").replace("\r\n", "\n")

    def matching_files(self, directory, patterns, expression):
        if self.staged:
            paths = self.blobs
        elif self.tree:
            paths = self.entries
        else:
            paths = (path.relative_to(ROOT).as_posix()
                     for pattern in patterns for path in (ROOT / directory).glob(pattern) if path.is_file())
        return {path for path in paths if expression.fullmatch(path)}

    def experiment_dates(self):
        return self.matching_files("knowledge/experiments", ("20*.md",), EXP_DATE)

    def changelog_dates(self):
        return self.matching_files("changelog", ("20*.md",), LOG_DATE)

    def round_evidence_files(self):
        return self.matching_files(
            "knowledge/experiments/data", ("*/manifest.json", "*/evidence/closeout.json"), ROUND_EVIDENCE
        )


def labeled_repo_links(source, text):
    for match in LINK.finditer(text):
        url = urlsplit(match[2] or match[3])
        if url.scheme or url.netloc:
            continue
        relative = unquote(url.path)
        target = posixpath.normpath(posixpath.join(posixpath.dirname(source), relative)) if relative else source
        yield match[1], (target, unquote(url.fragment))


def repo_links(source, text):
    for _, destination in labeled_repo_links(source, text):
        yield destination


def round_number(label):
    if label.isascii():
        return int(label)
    digits = {char: i for i, char in enumerate("零一二三四五六七八九")}
    total = value = 0
    for char in label:
        if char in digits:
            value = digits[char]
        else:
            total += (value or 1) * {"十": 10, "百": 100}[char]
            value = 0
    return total + value


def round_heading_states(text):
    return {
        round_number(heading[1]): bool(OPEN_TITLE.search(line))
        for line in text.splitlines()
        if (heading := ROUND_HEADING.match(line))
    }


def document_rounds(text):
    headings = {round_number(label) for label in ROUND_HEADING.findall(text)}
    rows = {int(match["linked"] or match["plain"]) for table in ROUND_TABLE.findall(text)
            for match in ROUND_ROW.finditer(table)}
    return headings | rows


def indexed_ranges(source, text, problems):
    ranges = {}
    logs = {}
    for line in text.splitlines():
        interval = ROUND_RANGE.search(line)
        links = set(repo_links(source, line))
        dates = {target for target, anchor in links
                 if not anchor and EXP_DATE.fullmatch(target)}
        if not interval or not dates:
            continue
        if len(dates) != 1:
            problems.append(f"{source} 的同一轮次范围指向多个日期页")
            continue
        page = dates.pop()
        start, end = int(interval[1]), int(interval[2] or interval[1])
        if page in ranges or start > end:
            problems.append(f"{source} 的轮次范围重复或倒置：{page}")
            continue
        ranges[page] = start, end
        logs[page] = {target for target, _ in links if LOG_DATE.fullmatch(target)}
    return ranges, logs


def short_list(items):
    values = sorted(items)
    suffix = f" 等共 {len(values)} 项" if len(values) > MAX_EXAMPLES else ""
    return "、".join(map(str, values[:MAX_EXAMPLES])) + suffix


def check_ranges(repo, ranges, problems):
    declared = Counter()
    present = set()
    for page, (start, end) in sorted(ranges.items()):
        expected = set(range(start, end + 1))
        declared.update(expected)
        if not repo.exists(page):
            continue
        text = repo.read(page)
        actual = document_rounds(text)
        present.update(actual & expected)
        if missing := expected - actual:
            problems.append(f"{page} 缺少轮次 {short_list(missing)}")
        if extra := actual - expected:
            problems.append(f"{page} 有索引范围外的轮次 {short_list(extra)}")
        if repeated := [key for key, n in Counter(ANCHOR.findall(text)).items() if n > 1]:
            problems.append(f"{page} 有重复轮次锚点 {short_list(repeated)}")
    if not declared:
        problems.append("没有从实验索引识别到逐轮记录范围")
    else:
        if gaps := set(range(1, max(declared) + 1)) - set(declared):
            problems.append(f"实验索引轮次跳号 {short_list(gaps)}")
        if overlaps := [number for number, count in declared.items() if count > 1]:
            problems.append(f"实验索引重复收录轮次 {short_list(overlaps)}")
    return present


def check_dated_rounds(repo, page, interval, logs, problems):
    start, end = interval
    expected = set(range(start, end + 1))
    if not repo.exists(page):
        return set()
    page_text = repo.read(page)
    anchors = set(ANCHOR.findall(page_text))
    if missing := [round_id for round_id in expected if f"r{round_id}" not in anchors]:
        problems.append(f"{page} 缺少固定轮次锚点 {short_list(missing)}")

    rows = {}
    open_rows = set()
    headings = round_heading_states(page_text)
    for table in ROUND_TABLE.findall(page_text):
        for line in table.splitlines():
            if not (match := ROUND_ROW.match(line)):
                continue
            round_id = int(match["linked"] or match["plain"])
            if round_id in rows:
                problems.append(f"{page} 的第 {round_id} 轮表格记录重复")
            if match["anchor"] and match["anchor"] != str(round_id):
                problems.append(f"{page} 的第 {round_id} 轮表格指向其他轮次")
            rows[round_id] = set(repo_links(page, line))

            fields = re.split(r"(?<!\\)\|", line[match.end():].strip().removesuffix("|"), maxsplit=2)
            if len(fields) != 3 or not all(field.strip() for field in fields[:2]):
                problems.append(f"{page} 的第 {round_id} 轮表格缺少研究方向或结果与状态")
                continue

            if fields[1].strip().startswith("进行中"):
                open_rows.add(round_id)
            evidence = fields[2]
            report_links = {target for target, _ in repo_links(page, evidence)
                            if target != page and not LOG_DATE.fullmatch(target)}
            notes = LINK.sub("", evidence).strip(" \t·、，。；")
            if not report_links and not notes:
                problems.append(f"{page} 的第 {round_id} 轮表格缺少证据入口或缺失说明")

    for round_id in sorted(open_rows | headings.keys()):
        if headings.get(round_id, False) != (round_id in open_rows):
            problems.append(f"{page} 的第 {round_id} 轮表格与小节标题的进行中状态不一致")

    round_logs = {}
    for path in sorted(logs):
        if not repo.exists(path):
            continue
        round_logs[path] = {}
        entries = round_logs[path]
        for entry in LOG_ROUND_ENTRY.finditer(repo.read(path)):
            if entry[1] != entry[2]:
                continue
            round_id = int(entry[1])
            if round_id in entries:
                if start <= round_id <= end:
                    problems.append(f"{path} 重复记录第 {round_id} 轮变更")
                continue
            links = set(repo_links(path, entry[0]))
            entries[round_id] = links, bool(OPEN_TITLE.search(entry["title"]))
    for round_id in sorted(expected):
        anchor = f"r{round_id}"
        entries = {path for path, links in round_logs.items() if round_id in links}
        if not entries:
            problems.append(f"{page} 对应的变更日志缺少第 {round_id} 轮标题或固定锚点")
            continue
        linked = {path for path in entries if (path, anchor) in rows.get(round_id, ())}
        if not linked:
            problems.append(f"{page} 的第 {round_id} 轮表格缺少同轮变更日志链接")
        for path in sorted(linked):
            links, is_open = round_logs[path][round_id]
            if (page, anchor) not in links:
                problems.append(f"{path} 的第 {round_id} 轮条目缺少同轮日期页回链")
            if is_open != (round_id in open_rows):
                problems.append(f"{path} 的第 {round_id} 轮与日期表的进行中状态不一致")
    return open_rows & expected


def check_round_navigation(repo, ranges, problems):
    if not ranges:
        return
    pages = sorted(ranges, key=ranges.__getitem__)
    for index, page in enumerate(pages):
        if not repo.exists(page):
            continue
        neighbors = pages[max(0, index - 1):index] + pages[index + 1:index + 2]
        links = {target for target, anchor in repo_links(page, repo.read(page)) if not anchor}
        for target in [EXPERIMENTS, *neighbors]:
            if target not in links:
                problems.append(f"{page} 缺少日期导航：{target}")


def check_latest_entries(entry_sources, ranges, present, open_rounds, problems):
    if not present:
        return
    latest = max(present)
    status = "进行中" if latest in open_rounds else "已结项"
    expected = {"最新登记": (latest, f"最新登记第 {latest} 轮（{status}）")}
    if closed := present - open_rounds:
        latest_closed = max(closed)
        expected["最新结项"] = latest_closed, f"最新结项第 {latest_closed} 轮"

    for source, content in entry_sources.items():
        links = list(labeled_repo_links(source, content))
        for prefix, (number, label) in expected.items():
            page = next(page for page, (start, end) in ranges.items() if start <= number <= end)
            anchor = f"r{number}"
            matching = [(title, destination) for title, destination in links if title.startswith(prefix)]
            if matching != [(label, (page, anchor))]:
                problems.append(f"{source} 的{prefix}入口应为「{label}」并指向 {page}#{anchor}")


def check_public_scores(repo, ranges, root, index, evidence, problems):
    """用日期表声明的最新固定单线程对照核对 README，旧档案与未计分诊断不参与。"""
    stages = {"首批": "full_lp_primary", "反序": "full_lp_confirmation"}
    labels = {f"固定单线程{kind}数据": kind for kind in stages}
    scores = {}
    for page in ranges:
        if not repo.exists(page):
            continue
        for table in ROUND_TABLE.findall(repo.read(page)):
            for line in table.splitlines():
                match = ROUND_ROW.match(line)
                if not match:
                    continue
                number = int(match["linked"] or match["plain"])
                for title, (target, _) in labeled_repo_links(page, line):
                    kind = labels.get(title)
                    if not kind:
                        continue
                    batch = scores.setdefault((number, page), {})
                    if kind in batch:
                        problems.append(f"{page} 第 {number} 轮重复登记{kind}成绩")
                    batch[kind] = target
    # 复算成功的公开对照可能整行漏登记。独立查归档，避免 README 与日期页一起滞后。
    for number, origins in evidence.items():
        if number < 273:
            continue
        directories = {origin.removesuffix("/evidence/closeout.json").removesuffix("/manifest.json")
                       for origin in origins if ROUND_EVIDENCE.fullmatch(origin)}
        for directory in sorted(directories):
            for kind, folder in (("首批", "public"), ("反序", "public-confirmation")):
                base = f"{directory}/evidence/{folder}"
                path = base + "/summary.json"
                replay = base + "/replay-proof.json"
                if not repo.exists(path) or not repo.exists(replay):
                    continue
                try:
                    receipt = json.loads(repo.read(replay))
                    result = json.loads(repo.read(path))
                    if (receipt.get("fully_identical") is not True or result.get("stage") not in stages.values()
                            or result.get("threads") != 1):
                        continue
                except (ValueError, AttributeError):
                    problems.append(f"无法解析公开对照复算记录：{base}")
                    continue
                if not any(n == number and batch.get(kind) == path for (n, _), batch in scores.items()):
                    problems.append(f"第 {number} 轮{kind}已复算，日期表缺少「固定单线程{kind}数据」：{path}")
    if not scores:
        return
    number, page = max(scores)
    batches = scores[number, page]
    if "首批" not in batches:
        problems.append(f"{page} 第 {number} 轮的固定单线程对照缺少首批数据")
    section = root.partition("\n## 做到了什么\n")[2].partition("\n## ")[0]
    entry = (page, f"r{number}")
    if entry not in set(repo_links(README, section)):
        problems.append(f"{README} 的成绩应指向 {page}#r{number}")
    if (f"固定单线程公开对照（第 {number} 轮）", entry) not in set(labeled_repo_links(EXPERIMENTS, index)):
        problems.append(f"{EXPERIMENTS} 未指向最新固定单线程对照第 {number} 轮")
    rows = [[item.strip() for item in line.strip("|").split("|")]
            for line in section.splitlines() if line.startswith("|")]
    for kind, stage in stages.items():
        if kind not in batches:
            if any(row[0].startswith(kind) for row in rows):
                problems.append(f"{README} 仍有第 {number} 轮未登记的{kind}成绩")
            continue
        path = batches[kind]
        if not re.fullmatch(r"knowledge/experiments/data/[\w-]+/evidence/[\w-]+/summary\.json", path) or not repo.exists(path):
            problems.append(f"第 {number} 轮{kind}成绩路径无效：{path}")
            continue
        try:
            result = json.loads(repo.read(path))
            if (result["round"], result["stage"], result["threads"], result["sgm_shift_seconds"]) != (number, stage, 1, 10):
                raise ValueError("轮次、批次、线程数或移位量与登记不符")
            arms = [result["arms"][name] for name in ("baseline", "stock", "candidate", "highs")]
            expected = {
                "达标": [f"{arm['quality']}/{arm['runs']}" for arm in arms],
                "端到端": [f"{1000 * arm['wall_sgm10_seconds']:.3f}" for arm in arms],
                "求解与验算": [f"{1000 * arm['numerical_sgm10_seconds']:.3f}" for arm in arms],
            }
        except (ValueError, KeyError, TypeError, OverflowError) as error:
            problems.append(f"{path} 无法核对固定单线程成绩：{error}")
            continue
        for metric, values in expected.items():
            label = kind + metric
            if [row[1:] for row in rows if row[0] == label] != [values]:
                problems.append(f"{README} 第 {number} 轮「{label}」应与 {path} 一致：{' | '.join(values)}")


def evidence_round_sources(repo, log_paths, problems):
    observed = {}
    for path in sorted(repo.round_evidence_files()):
        try:
            content = json.loads(repo.read(path))
        except json.JSONDecodeError:
            problems.append(f"逐轮归档无法解析为 JSON：{path}")
            continue
        if not isinstance(content, dict) or "round" not in content:
            continue
        number = content["round"]
        if type(number) is not int or number < 1:
            problems.append(f"逐轮归档的 round 字段应为正整数：{path}")
            continue
        observed.setdefault(number, set()).add(path)

    for path in sorted(log_paths):
        for entry in LOG_ROUND_ENTRY.finditer(repo.read(path)):
            if entry[1] == entry[2]:
                observed.setdefault(int(entry[1]), set()).add(path)
    return observed


def worktree_round_sources(repo, problems):
    observed = evidence_round_sources(repo, repo.changelog_dates(), problems)
    states = {}
    pages = {path for path in repo.experiment_dates() if path.endswith("-自主LP迭代记录.md")}
    ranges = {}
    if repo.exists(EXPERIMENTS):
        ranges, _ = indexed_ranges(EXPERIMENTS, repo.read(EXPERIMENTS), problems)
    for path in sorted(pages | ranges.keys()):
        if not repo.exists(path):
            continue
        text = repo.read(path)
        numbers = document_rounds(text)
        if path in pages:
            states.update({number: (is_open, path) for number, is_open in round_heading_states(text).items()})
        else:
            start, end = ranges[path]
            numbers = {number for number in numbers if start <= number <= end}
        for number in numbers:
            observed.setdefault(number, set()).add(path)
    return observed, states


def check_documents(repo, problems):
    sources = {README, EXPERIMENTS, CHANGELOG}
    if missing := {source for source in sources if not repo.exists(source)}:
        problems.extend(f"缺少文档入口：{source}" for source in sorted(missing))
        return set(), set(), 0

    for path in (AGENTS, GOVERNANCE, CHECKER):
        if not repo.exists(path):
            problems.append(f"归档规则或校验脚本未纳入该版本：{path}")
    sources.update(path for path in (AGENTS, GOVERNANCE) if repo.exists(path))

    index = repo.read(EXPERIMENTS)
    dates = {path for path, _ in repo_links(EXPERIMENTS, index) if EXP_DATE.fullmatch(path)}
    log_dates = {path for path, _ in repo_links(CHANGELOG, repo.read(CHANGELOG)) if LOG_DATE.fullmatch(path)}
    ranges, indexed_logs = indexed_ranges(EXPERIMENTS, index, problems)
    root = repo.read(README)
    root_ranges, _ = indexed_ranges(README, root, problems)
    dated_rounds = {page for page in repo.experiment_dates() if page.endswith("-自主LP迭代记录.md")}
    if missing_ranges := dated_rounds - ranges.keys():
        problems.append(f"实验索引缺少日期页的轮次范围：{short_list(missing_ranges)}")
    actual_logs = repo.changelog_dates()
    expected_logs = actual_logs | {"changelog/" + posixpath.basename(page)[:10] + ".md" for page in dated_rounds}
    for log in sorted(expected_logs - log_dates):
        problems.append(f"变更日志索引未收录：{log}")
    open_rounds = set()
    for page, interval in sorted(ranges.items()):
        start, end = interval
        if root_ranges.get(page) != interval:
            problems.append(f"{README} 未同步 {page} 的第 {start}–{end} 轮日期入口")
        if page in dated_rounds:
            open_rounds.update(check_dated_rounds(
                repo, page, interval, indexed_logs[page] & log_dates, problems
            ))
    for page in sorted(root_ranges.keys() - ranges.keys()):
        problems.append(f"{README} 的日期范围未被实验索引收录：{page}")
    if (EXPERIMENTS, "") not in set(repo_links(README, root)):
        problems.append(f"{README} 缺少实验索引入口")
    present = check_ranges(repo, ranges, problems)
    check_round_navigation(repo, ranges, problems)
    evidence = evidence_round_sources(repo, actual_logs, problems)
    check_public_scores(repo, ranges, root, index, evidence, problems)
    check_latest_entries({README: root, EXPERIMENTS: index}, ranges, present, open_rounds, problems)
    if not ranges:
        for page in sorted(dates | dated_rounds):
            if repo.exists(page):
                present.update(document_rounds(repo.read(page)))
        if present and (gaps := set(range(1, max(present) + 1)) - present):
            problems.append(f"该版本可见日期页轮次不连续，缺少 {short_list(gaps)}")

    for number, origins in sorted(evidence.items()):
        if number not in present:
            problems.append(f"第 {number} 轮有归档或变更日志但未纳入逐轮文档：{short_list(origins)}")

    links_checked = 0
    for source in sorted(sources | dates | log_dates, reverse=True):
        if not repo.exists(source):
            continue
        links = set(repo_links(source, repo.read(source)))
        links_checked += len(links)
        for target, anchor in sorted(links):
            if target == ".." or target.startswith(("../", "/")):
                problems.append(f"{source} 的链接超出仓库：{target}")
            elif "\\" in target:
                problems.append(f"{source} 的链接路径应使用正斜杠：{target}")
            elif target != "." and not repo.exists(target):
                problems.append(f"{source} 的链接目标缺失：{target}")
            elif target.endswith(".md") and ROUND_FRAGMENT.fullmatch(anchor):
                if anchor not in ANCHOR.findall(repo.read(target)):
                    problems.append(f"{source} 的轮次锚点缺失：{target}#{anchor}")
    return present, open_rounds, links_checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    version = parser.add_mutually_exclusive_group()
    version.add_argument("--revision", metavar="REV", help="核对指定 Git 树，默认核对工作区")
    version.add_argument("--staged", action="store_true", help="只读核对已纳入 Git 待提交版本的文件")
    parser.add_argument("--through", metavar="N", type=int, help="要求至少覆盖到第 N 轮")
    parser.add_argument("--match-worktree", action="store_true",
                        help="核对待提交版本或指定版本与工作区的轮次及结项状态")
    args = parser.parse_args()
    if args.through is not None and args.through < 1:
        parser.error("--through 必须是正整数")
    if args.match_worktree and not (args.staged or args.revision):
        parser.error("--match-worktree 需要与 --staged 或 --revision 一起使用")
    sys.stdout.reconfigure(encoding="utf-8", errors="backslashreplace")
    sys.stderr.reconfigure(encoding="utf-8", errors="backslashreplace")
    try:
        repo = Repository(args.revision, staged=args.staged)
        problems = []
        rounds, open_rounds, links = check_documents(repo, problems)
        worktree, states = worktree_round_sources(Repository(None), problems) if args.match_worktree else ({}, {})
    except (OSError, ValueError) as error:
        print(f"无法完成实验文档核对：{error}", file=sys.stderr)
        return 2
    latest = max(rounds, default=0)
    if args.through is not None and latest < args.through:
        problems.insert(0, f"要求覆盖到第 {args.through} 轮，实际只到第 {latest} 轮")
    worktree_latest = max(worktree, default=0)
    if latest < worktree_latest:
        problems.insert(0, f"当前工作区已知第 {worktree_latest} 轮，该版本实际只到第 {latest} 轮。"
                           f"工作区来源：{short_list(worktree[worktree_latest])}")
    for number in sorted(states.keys() & rounds):
        is_open, source = states[number]
        if is_open != (number in open_rounds):
            worktree_status = "进行中" if is_open else "已结项"
            version_status = "已结项" if is_open else "进行中"
            problems.append(f"第 {number} 轮工作区为「{worktree_status}」，该版本为「{version_status}」。"
                            f"工作区来源：{source}")
    domain = f"{min(rounds)}–{latest}" if rounds else "无"
    required = f"，要求覆盖到第 {args.through} 轮" if args.through is not None else ""
    if args.match_worktree:
        required += f"，当前工作区已知最新第 {worktree_latest} 轮" if worktree_latest else "，工作区暂无轮次证据"
    print(f"{repo.label}：记录轮次 {domain}（{len(rounds)} 轮）{required}，直接链接 {links} 条，问题 {len(problems)} 项。")
    for problem in problems[:MAX_EXAMPLES]:
        print(f"- {problem}")
    if len(problems) > MAX_EXAMPLES:
        print(f"另有 {len(problems) - MAX_EXAMPLES} 项。")
    return int(bool(problems))


if __name__ == "__main__":
    raise SystemExit(main())
