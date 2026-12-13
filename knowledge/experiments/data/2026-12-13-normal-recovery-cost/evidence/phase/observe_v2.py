"""保持第 276 轮候选的命令行和质量协议，单独读取六阶段观察文件。"""
import gzip, json, os, runpy, sys
from pathlib import Path
from copy import deepcopy
from uuid import uuid4

here = Path(__file__).resolve().parent
root = here.parents[1]
refdir = root / ".tools/solver-r276-20261213/public"
sys.path.insert(0, str(refdir))
import performance as perf

sha, read, save, require = perf.sha, perf.read, perf.save, perf.require
schema = root / "knowledge/experiments/data/2026-11-20-normal-phase-observation/evidence/phase_schema.py"
build = here / "observer/proof.json"
frozen = refdir / "fresh-use.json"
ref = refdir / "fresh-use-run/runs.jsonl"
pins = {
    schema: "228ab43c9d133d39003c9fadd942fd1e414c217eb57a427c0c51ab264b2a4730",
    build: "eab2d13e18d49b5780ce1516eb86db250e3a291d2ff45c7f59eeb8361dad6a16",
    frozen: "15462f2e0d1030f7ddbcd05de32fe741818ea10a8831aaf99b51e502bc0219a3",
    ref: "2cc7a498a9f885c7a75098858f3ae2dcc6af1334ecc3cf04e88de4384b95d9ca",
    ref.with_name("replay-proof.json"): "a7b3290b4008a2c637e34827f276ee5fc787ed5e393b0a92fdaf88078f98413d",
    Path(perf.__file__): "ecc92a1bc561ee48c4a2c326fd459af66a3e6f2395f943e62b5f9cac60d088dd",
}
pfile = here / "plan-v2.json"
out = here / "diagnostic-v2"
raw = out / "observations.jsonl.gz"
sdir = out / "sidecars"


def main(mode):
    require(mode in ("freeze", "capture", "verify", "replay"), "运行方式不符")
    require(all(sha(k) == v for k,v in pins.items()), "依赖有变化")
    info = read(build)
    require(sha(Path(info["exe"])) == info["exe_sha256"] and sha(here/"build_observer.py") == info["script_sha256"], "构建已变化")
    phase = runpy.run_path(str(schema))
    key = phase["ENVIRONMENT"]
    old, engine, comp = perf.make_plan("fresh-use", read(frozen)["matched_build_sha256"])
    require(engine.identical(old, read(frozen)) and read(ref.with_name("replay-proof.json"))["fully_identical"], "上轮计划不可复现")
    plan = deepcopy(old)
    plan.update(round=277, role="unscored_normal_phase_observation", scored=False,
                candidate=info["exe"], candidate_sha256=info["exe_sha256"], storage_abi=info["storage_abi"],
                script_sha256=sha(Path(__file__)), parent_sha256={str(k):v for k,v in pins.items()}, jobs=[])
    plan["protected"][info["exe"]] = info["exe_sha256"]
    references = []
    with ref.open(encoding="utf-8") as stream:
        for job, row in zip(old["jobs"],map(json.loads,stream),strict=True):
            if job["arm"] != "candidate":
                continue
            entry = job["entry"]
            require(row["arm"]=="candidate" and entry["command"]==row["command"] and row["quality_pass"]
                    and entry["expected_options"]["threads"]==1 and job["environment"]=={}
                    and entry["command"][entry["command"].index("--ipm-profile")+1]=="off", "主对照不符")
            adjusted = deepcopy(job)
            adjusted["entry"]["command"][0] = info["exe"]
            engine.p.check_command(adjusted["entry"])
            plan["jobs"].append(adjusted)
            references.append(row)
    require(len(references)==182 and {(v["model_index"],v["repetition"]) for v in references}
            == {(i,j) for i in range(91) for j in range(2)}, "公开任务缺失")
    engine.p.check_protected(plan)
    token = uuid4().hex
    if mode=="freeze":
        save(pfile,plan)
        print("冻结", len(references), sha(pfile))
        return
    require(engine.identical(read(pfile),plan), "冻结计划有变化")
    validator = engine.p.load_validator(plan)
    if mode=="capture":
        require(not any(n.upper().startswith(("SOLVER_NORMAL_", "SOLVER_AAT_UPDATE_OBSERVATION_", "SOLVER_R", "SOLVER_V"))
                        or n.upper()=="LLVM_PROFILE_FILE" for n in os.environ), "检测到额外开关")
        worker = engine.old.imported(engine.WORKER, "r277_worker")
        with engine.share().hold_readonly([pfile,plan["candidate"],frozen,ref,build,Path(__file__)]):
            out.mkdir()
            sdir.mkdir()
            with gzip.open(raw,"xt",encoding="utf-8",newline="\n") as stream:
                for i,job in enumerate(plan["jobs"]):
                    side = sdir / f"{i:03d}.json"
                    require(not side.exists(), "观察文件已存在")
                    os.environ[key] = str(side)
                    try:
                        with engine.child_launch(engine.p,job["entry"]["command"],"candidate",job["environment"]) as env:
                            row = worker.execute(job,plan,i,validator,engine.p)
                    finally:
                        del os.environ[key]
                    row["actual_child_environment"] = env
                    row["phase_environment"] = {key:str(side)}
                    row["sidecar_sha256"] = sha(side) if side.is_file() else None
                    row["sidecar"] = side.read_bytes().decode("utf-8",errors="replace") if side.is_file() else None
                    print(json.dumps(row,ensure_ascii=False,allow_nan=False),file=stream,flush=True)
                    if i==0 or i%45==44 or i==181:
                        print(i+1,row["quality_pass"],bool(row["sidecar"]),flush=True)
            engine.p.check_protected(plan)
        save(out/"run-proof.json",dict(round=277,scored=False,processes=182,process_token=token,
                                      raw_sha256=sha(raw),plan_sha256=sha(pfile)))
        return
    receipt = read(out/"run-proof.json")
    require(receipt["raw_sha256"]==sha(raw) and receipt["plan_sha256"]==sha(pfile), "原件有变化")
    rows, errors = [], []
    with gzip.open(raw,"rt",encoding="utf-8") as stream:
        for i,(job,refrow,line) in enumerate(zip(plan["jobs"],references,stream,strict=True)):
            row = engine.p.benchmark.strict_json(line)
            side = sdir / f"{i:03d}.json"
            result = dict(index=i,model_index=refrow["model_index"],repetition=refrow["repetition"],
                          used_search=bool(refrow["coupled_marker"]["krylov_completed"]),
                          quality=row["quality_pass"], original_wall=refrow["elapsed_wall_seconds"],
                          measured_wall=row["elapsed_wall_seconds"], exact=False)
            rows.append(result)
            try:
                perf.previous.verify_run_row(row,job,plan,i,engine,validator)
                require(row["actual_child_environment"]==refrow["actual_child_environment"] and
                        row["phase_environment"]=={key:str(side)}, "进程环境有变化")
                diff = perf.previous.trace_differences(row,refrow,engine,comp)
                require(not diff, "非计时差异 " + str(diff[:4]))
                result["exact"] = True
                require(row["quality_pass"] and row["returncode"]==0, "原模型未通过")
                require(side.is_file() and sha(side)==row["sidecar_sha256"] and
                        side.read_bytes()==row["sidecar"].encode("utf-8"), "诊断附件不符")
                payload = engine.p.benchmark.strict_json(row["sidecar"])
                phase["validate"](payload,row,job,plan)
                stats = phase["summarize"](payload)
                result.update(backend=row["report"]["ipm_factor_backend"],windows=stats["phase_window_seconds"],
                              clock=payload["clock"], calls={v["phase"]:v["calls"] for v in payload["phases"]},
                              unassigned=stats["inclusive_unassigned_seconds"])
            except (ValueError, KeyError, TypeError, AssertionError, RuntimeError) as err:
                errors.append(dict(index=i,reason=str(err)[:350]))
    require(len(rows)==182, "记录数不符")
    summary = dict(round=277, scored=False, raw_sha256=sha(raw), plan_sha256=sha(pfile), run_sha256=sha(out/"run-proof.json"),
                   rows=rows, exact=sum(r["exact"] for r in rows), quality=sum(r["quality"] for r in rows),
                   files=len(list(sdir.iterdir())), errors=errors)
    print(summary["quality"],summary["exact"],summary["files"],len(errors),errors[:2])
    if mode=="verify":
        save(out/"summary.json",summary)
    else:
        require(engine.identical(summary,read(out/"summary.json")), "复算不一致")
        save(out/"replay.json",dict(round=277,scored=False,summary_sha256=sha(out/"summary.json"),process_token=token,
                                  identical=True,quality=summary["quality"],exact=summary["exact"],errors=len(errors)))


if __name__=="__main__":
    main(sys.argv[1])
