"""从已核对的第 276 轮候选链接命令生成仅用于阶段诊断的隔离程序。"""
import json, hashlib, subprocess, re
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parents[1]
release = root / "build/release"
previous = root / ".tools/solver-r276-20261213/fresh-candidate"
out = here / "observer"


def sha(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()


def require(value, why):
    if not value:
        raise ValueError(why)


def run(label, args):
    with (out / (label + ".log")).open("xb") as f:
        subprocess.run(args, stdout=f, stderr=subprocess.STDOUT, cwd=release, check=True)
    commands[label] = args


commands = {}
prior = previous / "proof.json"
require(sha(prior) == "e2cd5d5ef6dad7d843a9249361dbc802adf585fd0aae0d6f0211e3d251521c51", "候选构建凭据有变化")
proof = json.loads(prior.read_text(encoding="utf-8"))
require(proof["passed"] and proof["exe_sha256"] == sha(proof["exe"]), "候选不一致")
locked = dict(proof["locked_inputs"])
locked[proof["object"]] = proof["object_sha256"]
locked[proof["archive"]["path"]] = proof["archive"]["sha256"]
argv = proof["link_argv"].copy()
cc = argv[0]
graph = release / "build.ninja"
sources = ["src/normal_cholesky.cpp", "scripts/observe_normal_storage.cpp"]
for p in [prior, graph, Path(cc), root / "include/solver/detail/normal_storage_observation.hpp", *[root / v for v in sources]]:
    locked.setdefault(str(p), sha(p))
for arg in argv[1:]:
    if not arg.startswith("-") and arg.endswith((".obj", ".a")):
        p = (release / arg).resolve()
        locked.setdefault(str(p), sha(p))
require(all(sha(p) == digest for p, digest in locked.items()), "输入散列不一致")
graph_text = graph.read_text(encoding="utf-8")
out.mkdir()
macros = subprocess.check_output([cc, "-dM", "-E", "-x", "c++", "-"], input=b"").decode()
abi = {k: int(re.search(r"#define __" + k.upper() + r"__ (\d+)", macros)[1]) for k in ("sizeof_double", "sizeof_long_double")}
objects = []
for src in sources:
    edge = graph_text.split("build CMakeFiles/observe_normal_storage.dir/" + src + ".obj: ",1)[1].split("\n\n",1)[0]
    flags = []
    for key in ("DEFINES", "FLAGS", "INCLUDES"):
        flags.extend(re.search(r"  " + key + r" = (.+)", edge)[1].replace(chr(92) + '"','"').split())
    require("-DSOLVER_NORMAL_STORAGE_OBSERVATION=1" in flags and "-O3" in flags and
            "-DEIGEN_DONT_PARALLELIZE" in flags and not any("profile" in v for v in flags), "观察配置有变化")
    obj = str(out / (Path(src).name + ".obj"))
    run(Path(src).stem, [cc, *flags, "-o", obj, "-c", str(root / src)])
    objects.append(obj)
lib = "libsolver_normal_cholesky.a"
require(argv.count(lib) == 2, "链接项数有变化")
argv = [a for a in argv if a != lib]
argv[argv.index("-o"):argv.index("-o")] = ["-Wl,--wrap=malloc,--wrap=free", *objects]
exe = out / "observe.exe"
argv[argv.index("-o") + 1] = str(exe)
for i, a in enumerate(argv):
    if a.startswith("-Wl,-Map,"):
        argv[i] = "-Wl,-Map," + str(out / "observe.map")
    if a.startswith("-Wl,--out-implib,"):
        argv[i] = "-Wl,--out-implib," + str(out / "observe.dll.a")
run("link", argv)
linkmap = (out / "observe.map").read_text(encoding="utf-8", errors="replace")
require(lib not in linkmap and all(v in linkmap for v in ("normal_cholesky.cpp.obj", "observe_normal_storage.cpp.obj","ipm.cpp.obj","__wrap_malloc","__wrap_free")), "链接来源检查失败")
require(all(sha(p) == digest for p, digest in locked.items()), "构建中输入发生变化")
result = dict(round=277, scored=False, script_sha256=sha(__file__), commands=commands,
              storage_abi=abi, inputs=locked, objects={k:sha(k) for k in objects}, exe=str(exe), exe_sha256=sha(exe),
              link_map_sha256=sha(out / "observe.map"))
(out / "proof.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf-8",newline="\n")
print(abi,sha(exe))
