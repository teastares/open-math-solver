"""在正式 DD85 上重放冻结 R214 的 91 条候选首重复，验证并保留阶段账本。"""

from base64 import b64encode
from copy import deepcopy
import gzip
from hashlib import file_digest, sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode=True
SCRIPT=Path(__file__).resolve()
WORK=SCRIPT.parent
REPO=WORK.parents[1]
DATA=REPO/"knowledge/experiments/data"
RELEASE=REPO/"build/release"
EXE=RELEASE/"solver.exe"
DD85="dd85efd14353a602fdf4542091d5ff1f12df15399c5bdfb6b7addf407ff15e85"
R214=DATA/"2026-12-04-hsd-packed-direction-replication"
R214_SHA="090d6660e956a4564396306106455165b647ed33dfa9b62c3250e43b20dec018"
R215=DATA/"2026-12-04-hsd-packed-release-reproduction/manifest.json"
R215_SHA="192c98be31e483bcd8460b8899718bd3eb88480faf4cabbdbf79621aae0b5638"
PROFILE=DATA/"2026-12-03-normal-packed-recovery/evidence/profile/profile.py"
PROFILE_SHA="ede61e6c120c5fd5140593f912a3005e005b0f30c9e39f9133c4f640de9dbe85"
TRACE=DATA/"2026-11-15-partial-augmented-live/evidence/profile_production.py"
TRACE_SHA="9d1a9fdba9f41c3baf97719c2118c6e0ae5fce5121698e88ecf1baf9c81bcf7d"
CAMPAIGN=DATA/"2026-11-20-normal-entry32/evidence/campaign.py"
SHARING=R214/"evidence/protocol/windows_sharing.py"
SHARING_SHA="15e551c23df8294d10b3328675b64dc101173fb6586c75c3b7dfc484a4542757"
PARENT_PLAN="evidence/confirmation-plan.json.gz"
PARENT_RAW="evidence/public-confirmation/runs.jsonl.gz"
PARENT_PROOF="evidence/public-confirmation/run-proof.json"
PLAN=WORK/"profile-plan.json"
OUTPUT=WORK/"profile"
ARM="dd85_profile"
sys.path.insert(0,str(REPO/"scripts"))
import replay_lp_protocol as protocol


def require(condition,message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream,"sha256").hexdigest()


def load(path,name):
    spec=spec_from_file_location(name,path)
    module=module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def frozen():
    r214=R214/"manifest.json"
    require(sha(r214)==R214_SHA and sha(R215)==R215_SHA,"R214 或正式 R215 归档身份改变")
    manifest,production=(protocol.read(path) for path in (r214,R215))
    require(manifest["round"]==214 and manifest["candidate_sha256"]==DD85
            and production["round"]==215 and production["production_adoption"] is True
            and production["official_solver_sha256"]==DD85 and production["related_result_manifest_sha256"]==R214_SHA
            and len(production["active_sources"])==158 and len(production["release_files"])==5,
            "已采用的正式程序与 R214 公开候选未建立相同字节身份")
    protected={str(r214):R214_SHA,str(R215):R215_SHA,str(PROFILE):PROFILE_SHA,str(TRACE):TRACE_SHA,
               str(SHARING):SHARING_SHA,str(SCRIPT):sha(SCRIPT)}
    protected.update({str(REPO/name):digest for name,digest in production["active_sources"].items()})
    protected.update({str(RELEASE/name):digest for name,digest in production["release_files"].items()})
    names=(PARENT_PLAN,PARENT_RAW,PARENT_PROOF)
    for name in names:
        path=R214/name
        item=manifest["files"][name]
        require(path.stat().st_size==item["bytes"] and sha(path)==item["sha256"],"R214 归档原件改变："+name)
        protected[str(path)]=item["sha256"]
    plan_bytes=gzip.decompress((R214/PARENT_PLAN).read_bytes())
    hashed=sha256(plan_bytes).hexdigest()
    saved=protocol.read(R214/PARENT_PROOF)
    require(hashed==manifest["uncompressed_sha256"][PARENT_PLAN]==saved["plan_sha256"]
            and saved["raw_sha256"]==manifest["uncompressed_sha256"][PARENT_RAW]
            and saved["processes"]==546,"R214 公开反序计划、原件和回执未绑定")
    old=protocol.benchmark.strict_json(plan_bytes.decode("utf-8"))
    require(old["round"]==214 and old["stage"]=="full_lp_confirmation" and old["preflight_only"] is False
            and old["reverse_confirmation"] is True and old["candidate_sha256"]==DD85
            and Path(old["repo"]).resolve()==REPO and len(old["jobs"])==546
            and (old["model_count"],old["repeats"],old["threads"],old["seed"],old["time_limit"],old["wall_timeout"])
            ==(91,2,1,0,5,35),"R214 反序公开计划参数不符")
    deps=(CAMPAIGN,CAMPAIGN.with_name("leaf_marker.py"),Path(old["validation_protocol"]),
          Path(old["historical_validation_protocol"]),Path(protocol.__file__),
          Path(protocol.compare_lp.__file__),Path(protocol.benchmark.__file__))
    protected.update({str(path):old["protected"][str(path)] for path in deps})
    jobs=[]
    for old_index,job in enumerate(old["jobs"]):
        entry=job["entry"]
        if job["arm"]!="candidate" or entry["repetition"]!=0:
            continue
        protocol.check_command(entry)
        require(job["leaf_enabled"] is False and job["environment"]=={}
                and entry["backend"]=="ipm" and entry["variant"]=="diagnostic_on"
                and entry["command"][0]==old["candidate"] and entry["command"][2]==entry["input"]
                and entry["expected_options"]["ipm"]["profile"] is False
                and old["protected"][entry["input"]]==entry["sha256"],"原候选调度或正式参数不符")
        protected[entry["input"]]=entry["sha256"]
        changed=deepcopy(job)
        live=changed["entry"]
        offset=live["command"].index("--ipm-profile")+1
        require(live["command"][offset]=="off","原命令未明示关闭 profile")
        live["command"][0]=str(EXE)
        live["command"][offset]="on"
        live["expected_options"]["ipm"]["profile"]=True
        changed["historical_run_index"]=old_index
        jobs.append(changed)
    require(len(jobs)==91 and {x["entry"]["model_index"] for x in jobs}==set(range(91))
            and len({x["entry"]["sha256"] for x in jobs})==91,"原候选首重复不完整")
    require(protected[str(EXE)]==DD85 and protected[str(RELEASE/"build.ninja")]==production["official_graph_sha256"],
            "本机正式 exe 或配置图未在保护清单中")
    return dict(round=219,stage="production_profile",diagnostic_only=True,performance_comparison=False,
        executable=str(EXE),solver_sha256=DD85,official_graph_sha256=production["official_graph_sha256"],
        active_source_count=len(production["active_sources"]),release_file_count=len(production["release_files"]),
        prior_plan=str(R214/PARENT_PLAN),prior_plan_sha256=hashed,prior_raw=str(R214/PARENT_RAW),
        prior_raw_sha256=saved["raw_sha256"],prior_selection={"arm":"candidate","repetition":0},
        model_count=91,threads=1,seed=0,time_limit=5,wall_timeout=35,
        changed_cli_option="--ipm-profile on",validation_protocol=old["validation_protocol"],
        trace_projection="R214 完整轨迹、原计时与动态预算名单、唯一有意变更的 profile 开关",
        protected=protected,jobs=jobs)


def archived_rows(plan):
    selected={}
    by_index={job["historical_run_index"]:job for job in plan["jobs"]}
    digest=sha256()
    count=0
    with gzip.open(plan["prior_raw"],"rb") as raw:
        for index,line in enumerate(raw):
            digest.update(line)
            count+=1
            frozen_job=by_index.get(index)
            if frozen_job is None:
                continue
            row=protocol.benchmark.strict_json(line.decode("utf-8"))
            entry=frozen_job["entry"]
            left=entry["command"].copy()
            left[0]=row["command"][0]
            left[left.index("--ipm-profile")+1]="off"
            expected=deepcopy(entry["expected_options"])
            expected["ipm"]["profile"]=False
            require(row["run_index"]==index and row["arm"]=="candidate" and row["repetition"]==0
                    and row["model_index"]==entry["model_index"] and row["input"]==entry["input"]
                    and row["command"]==left and row["command"][0]!=str(EXE)
                    and row["solver_sha256_before"]==row["solver_sha256_after"]==DD85
                    and row["model_sha256"]==row["model_sha256_after"]==entry["sha256"]
                    and row["valid_process"] is row["quality_pass"] is True
                    and protocol.typed_equal(row["report"]["options"],expected),
                    "R214 前置归档运行与冻结首条命令不符")
            selected[index]=row
    require(count==546 and digest.hexdigest()==plan["prior_raw_sha256"] and len(selected)==91,
            "R214 解压确认原始流或 91 条候选记录不符")
    return selected


def record_profile(row,checker):
    try:
        return checker.check_profile(row["stderr"]),None
    except (ValueError,TypeError,KeyError) as error:
        return None,str(error)


def collect(plan):
    require(not OUTPUT.exists(),"禁止覆盖已存在阶段计时原件")
    prefixes=("SOLVER_NORMAL_","SOLVER_AAT_UPDATE_OBSERVATION_","SOLVER_R209_","SOLVER_R211_","SOLVER_R212_")
    require(not any(key.upper().startswith(prefixes) for key in os.environ),"环境含有额外求解器观察参数")
    checker=load(PROFILE,"r219_r200_profile_check")
    worker=load(CAMPAIGN,"r219_frozen_r214_worker")
    locked=load(SHARING,"r219_windows_sharing")
    validator=protocol.load_validator(plan)
    plan_sha=sha(PLAN)
    original_unknown=protocol.unknown_marker
    original_output=protocol.benchmark.output_text
    captured=[]

    def remember(value):
        captured.append(value)
        return original_output(value)

    protocol.unknown_marker=lambda stderr: original_unknown("\n".join(
        line for line in stderr.splitlines() if not line.startswith(checker.PROFILE_PREFIX)))
    protocol.benchmark.output_text=remember
    raw=OUTPUT/"runs.jsonl"
    try:
        with locked.hold_readonly([PLAN,EXE]):
            protocol.check_protected(plan)
            OUTPUT.mkdir(exist_ok=False)
            with raw.open("x",encoding="utf-8",newline="\n") as stream:
                for index,job in enumerate(plan["jobs"]):
                    captured.clear()
                    row=worker.execute(job,plan,index,validator,protocol)
                    row["source_arm"]=row["arm"]
                    row["arm"]=ARM
                    row["historical_run_index"]=job["historical_run_index"]
                    for name,value in zip(("stdout","stderr"),captured):
                        if isinstance(value,bytes) and value!=row[name].encode("utf-8"):
                            row[name+"_bytes_base64"]=b64encode(value).decode("ascii")
                    row["profile"],row["profile_error"]=record_profile(row,checker)
                    stream.write(json.dumps(row,ensure_ascii=False,allow_nan=False)+"\n")
                    stream.flush()
                    if (index+1)%15==0 or index==90:
                        print(f"{index+1}/91",flush=True)
                os.fsync(stream.fileno())
            protocol.check_protected(plan)
            require(sha(PLAN)==plan_sha,"运行期间冻结计划改变")
    finally:
        protocol.unknown_marker=original_unknown
        protocol.benchmark.output_text=original_output
    protocol.save(OUTPUT/"run-proof.json",dict(round=219,stage=plan["stage"],processes=len(plan["jobs"]),
         plan_sha256=plan_sha,raw_sha256=sha(raw),solver_sha256=DD85))


def compare_trace(baseline,row,worker,trace,checker):
    if not isinstance(row["report"],dict):
        return dict(equivalent_path=False,public_differences=["/"],private_differences=[],
                    process_differences=["report_missing"],dynamic_budget_differences=[],leaf_differences=[])
    projected=dict(row,report=deepcopy(row["report"]))
    ipm=projected["report"].get("options",{}).get("ipm")
    if isinstance(ipm,dict) and ipm.get("profile") is True:
        ipm["profile"]=False
    result=worker.implementation_compare(baseline,projected,trace.compare_pair,protocol)
    strict=checker.differences(checker.public_report(baseline),checker.public_report(projected))
    result["public_differences"]=strict
    result["equivalent_path"]=bool(result["equivalent_path"] and not strict)
    return result


def report(plan):
    proof=protocol.read(OUTPUT/"run-proof.json")
    raw=OUTPUT/"runs.jsonl"
    require(proof["round"]==219 and proof["stage"]==plan["stage"] and proof["processes"]==len(plan["jobs"])
            and proof["plan_sha256"]==sha(PLAN) and proof["raw_sha256"]==sha(raw)
            and proof["solver_sha256"]==DD85,"阶段输出与终态回执不符")
    baseline=archived_rows(plan)
    checker=load(PROFILE,"r219_r200_profile_check")
    worker=load(CAMPAIGN,"r219_frozen_r214_worker")
    comparator=load(TRACE,"r219_frozen_r214_trace")
    totals={name:dict.fromkeys(checker.STAGE_FIELDS,0) for name in checker.STAGES}
    result=[]
    failures=[]
    with raw.open(encoding="utf-8") as stream:
        for index,(line,job) in enumerate(zip(stream,plan["jobs"],strict=True)):
            row=protocol.benchmark.strict_json(line)
            entry=job["entry"]
            old_index=job["historical_run_index"]
            require(row["run_index"]==index and row["command"]==entry["command"] and row["input"]==entry["input"]
                    and row["model_index"]==entry["model_index"] and row["repetition"]==entry["repetition"]
                    and row["historical_run_index"]==old_index and row["arm"]==ARM and row["source_arm"]=="candidate",
                    "阶段运行记录和冻结命令顺序不符")
            profile,error=record_profile(row,checker)
            require(protocol.typed_equal((profile,error),(row["profile"],row["profile_error"])),
                    "原始 stderr 不能重建保存的阶段账本")
            mark=compare_trace(baseline[old_index],row,worker,comparator,checker)
            qualified=mark["equivalent_path"] and row["valid_process"] and row["quality_pass"] and error is None
            stages=profile["stages"] if profile else None
            if qualified:
                for name in checker.STAGES:
                    for field in checker.STAGE_FIELDS:
                        totals[name][field]+=stages[name][field]
            item={key:row[key] for key in ("run_index","model_index","model_sha256","input","arm","valid_process",
                 "quality_pass","quality_failure","profile_error","elapsed_wall_seconds","numerical_seconds")}
            item.update(qualified=qualified,trace_exact=mark["equivalent_path"],trace=mark,stages=stages,
                        total_inclusive_ns=profile["total_inclusive_ns"] if profile else None)
            result.append(item)
            if not qualified:
                failures.append({key:item[key] for key in ("run_index","model_index","input","quality_failure",
                                 "profile_error","trace")}|{key:row[key] for key in ("error","status","classification","returncode")})
    require(len(result)==91,"阶段记录不完整")
    qualified=[row for row in result if row["qualified"]]
    total_ns=sum(row["total_inclusive_ns"] for row in qualified)
    require(total_ns==sum(stage["exclusive_ns"] for stage in totals.values()),"合格阶段总计不闭合")
    protocol.save(OUTPUT/"summary.json",dict(round=219,stage=plan["stage"],diagnostic_only=True,
       processes=len(result),valid_count=sum(row["valid_process"] for row in result),
       quality_count=sum(row["quality_pass"] for row in result),
       profile_count=sum(row["stages"] is not None for row in result),
       exact_count=sum(row["trace_exact"] for row in result),qualified_count=len(qualified),
       qualified_total_ns=total_ns,qualified_stage_totals=totals,model_results=result,process_failures=failures,
       plan_sha256=proof["plan_sha256"],raw_sha256=proof["raw_sha256"],solver_sha256=DD85,
       prior_plan_sha256=plan["prior_plan_sha256"],prior_raw_sha256=plan["prior_raw_sha256"]))
    print(f"合格且与归档完整非计时轨迹一致 {len(qualified)}/91，阶段总计 {total_ns/1e9:.9f} 秒。")
    return 0 if len(qualified)==91 else 1


def main():
    if len(sys.argv)!=2 or sys.argv[1] not in ("freeze","run","report"):
        raise SystemExit("usage: profile_campaign.py freeze|run|report")
    action=sys.argv[1]
    expected=frozen()
    protocol.check_protected(expected)
    if action=="freeze":
        require(not PLAN.exists() and not OUTPUT.exists(),"拒绝覆盖阶段计时计划或原件")
        archived_rows(expected)
        protocol.save(PLAN,expected)
        print(f"已冻结 91 条 DD85 命令及 {len(expected['protected'])} 项原件。计划 SHA {sha(PLAN)}。")
    else:
        frozen_plan=protocol.read(PLAN)
        require(protocol.typed_equal(frozen_plan,expected),"现场冻结计划无法逐项再生")
        if action=="run":
            collect(frozen_plan)
        else:
            return report(frozen_plan)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
