"""核对实验索引、逐轮记录、变更日志及其直接链接。"""

import argparse
from collections import Counter
from functools import cache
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

    def experiment_dates(self):
        if self.tree or self.staged:
            return {path for path in self.entries if EXP_DATE.fullmatch(path)}
        return {path.relative_to(ROOT).as_posix() for path in (ROOT / EXPERIMENTS).parent.glob("20*.md")}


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
    headings = {}
    for line in page_text.splitlines():
        if heading := ROUND_HEADING.match(line):
            headings[round_number(heading[1])] = bool(OPEN_TITLE.search(line))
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


def check_documents(repo, problems):
    sources = {README, EXPERIMENTS, CHANGELOG}
    if missing := {source for source in sources if not repo.exists(source)}:
        problems.extend(f"缺少文档入口：{source}" for source in sorted(missing))
        return set(), 0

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
    for page in sorted(dated_rounds):
        log = "changelog/" + posixpath.basename(page)[:10] + ".md"
        if log not in log_dates:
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
    check_latest_entries({README: root, EXPERIMENTS: index}, ranges, present, open_rounds, problems)
    if not ranges:
        for page in sorted(dates | dated_rounds):
            if repo.exists(page):
                present.update(document_rounds(repo.read(page)))
        if present and (gaps := set(range(1, max(present) + 1)) - present):
            problems.append(f"该版本可见日期页轮次不连续，缺少 {short_list(gaps)}")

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
    return present, links_checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    version = parser.add_mutually_exclusive_group()
    version.add_argument("--revision", metavar="REV", help="核对指定 Git 树，默认核对工作区")
    version.add_argument("--staged", action="store_true", help="只读核对已纳入 Git 待提交版本的文件")
    parser.add_argument("--through", metavar="N", type=int, help="要求至少覆盖到第 N 轮")
    args = parser.parse_args()
    if args.through is not None and args.through < 1:
        parser.error("--through 必须是正整数")
    sys.stdout.reconfigure(encoding="utf-8", errors="backslashreplace")
    sys.stderr.reconfigure(encoding="utf-8", errors="backslashreplace")
    try:
        repo = Repository(args.revision, staged=args.staged)
        problems = []
        rounds, links = check_documents(repo, problems)
    except (OSError, ValueError) as error:
        print(f"无法完成实验文档核对：{error}", file=sys.stderr)
        return 2
    latest = max(rounds, default=0)
    if args.through is not None and latest < args.through:
        problems.insert(0, f"要求覆盖到第 {args.through} 轮，实际只到第 {latest} 轮")
    domain = f"{min(rounds)}–{latest}" if rounds else "无"
    required = f"，要求覆盖到第 {args.through} 轮" if args.through is not None else ""
    print(f"{repo.label}：记录轮次 {domain}（{len(rounds)} 轮）{required}，直接链接 {links} 条，问题 {len(problems)} 项。")
    for problem in problems[:MAX_EXAMPLES]:
        print(f"- {problem}")
    if len(problems) > MAX_EXAMPLES:
        print(f"另有 {len(problems) - MAX_EXAMPLES} 项。")
    return int(bool(problems))


if __name__ == "__main__":
    raise SystemExit(main())
