"""为正式重建保存完整的旧发行目录、两份 C++ 源及其身份。"""
from pathlib import Path
import sys, os, shutil, hashlib, json, stat, time
sys.dont_write_bytecode = True
import reproduce as r
from reproduce import ROOT, HERE, RELEASE, require, sha, save

WORK = HERE / "adoption"
BACKUP = WORK / "previous-release"
old = json.loads(r.MANIFEST.read_bytes())


def identity(path):
    s=path.stat()
    return [s.st_dev,s.st_ino]


def ordinary(path):
    require(not path.is_symlink() and not path.is_junction() and path.resolve()==path.absolute()
            and path.is_relative_to(ROOT),f"目录或文件指向意外位置 {path}")


def preflight():
    require(HERE==ROOT/".tools/solver-r278-qualify-20261213" and RELEASE==ROOT/"build/release"
            and BACKUP==ROOT/".tools/solver-r278-qualify-20261213/adoption/previous-release", "目录变化")
    for path in (ROOT,ROOT/".tools",HERE,ROOT/"build",RELEASE,*r.VIRTUAL):
        ordinary(path)
    require(sha(HERE/"probe/reproduction-proof.json")=="ddadfa9667740b2396d13be28d9e50f23b6c71d4da106d05bb2a17cbda21e8ab",
            "未通过隔离验证")
    require(sha(r.PREP.parent/"release/official/verification.json")=="e92998a11e7f5e1c688f437711ad134cda5839318b4100440b83bd9c6eec63ab"
            and sha(r.PREP.parent/"release/official/results/closeout.json")=="dac463c8cff00f5c63a93fad7381cfdd2fb4b486a0455dfb9d8c4bd1c090cbcb",
            "未通过六阶段验证")
    require(sha(r.PREP.parent/"paired-confirmation-proof.json")=="0ce7aaf647f7003a8421854720c3850fa18d559b7e4b8a59ac394cb996e90f6c",
            "两批证明不一致")
    r.snapshot()


def inventory(path):
    records={}
    for base,dirs,files in os.walk(path):
        for name in dirs+files:
            f=Path(base)/name
            st=f.lstat()
            require(not (st.st_file_attributes & stat.FILE_ATTRIBUTE_REPARSE_POINT), f"发现重解析点 {f}")
            if stat.S_ISREG(st.st_mode):
                records[f.relative_to(path).as_posix()] = (st.st_size,st.st_mtime_ns)
    return records


def main():
    preflight()
    WORK.mkdir(exist_ok=False)
    before=inventory(RELEASE)
    require(shutil.disk_usage(HERE).free>sum(v[0] for v in before.values())+4*1024**3, "备份空间不足")
    states={}
    for file,source in r.VIRTUAL.items():
        key=file.relative_to(ROOT).as_posix()
        backup=WORK/"original"/key
        backup.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(file,backup)
        require(sha(backup)==sha(file)==old["active_sources"][key],"原源码有变化")
        states[key]=dict(before=sha(file),after=sha(source),mtime=file.stat().st_mtime_ns)
    print("准备备份",len(before),"个文件",flush=True)
    shutil.copytree(RELEASE,BACKUP,symlinks=True)
    require(inventory(BACKUP)==before==inventory(RELEASE),"备份的文件清单或修改时间不同")
    for k,v in old["release_files"].items():
        require(sha(BACKUP/k)==sha(RELEASE/k)==v,"发行文件备份校验失败")
    preflight()
    save(WORK/"intent.json",dict(round=278,sources=states,source_count=len(old["active_sources"]),
         original_manifest_sha256=sha(r.MANIFEST),original_release_files=old["release_files"],
         release_id=identity(RELEASE),backup_id=identity(BACKUP),backup_count=len(before),
         inventory_sha256=hashlib.sha256(json.dumps(before,sort_keys=True).encode()).hexdigest(),
         measured_sha256=sha(r.REF_EXE),backup_tool_sha256=sha(Path(__file__))))
    print("旧发行文件和两份原始源码已核验",flush=True)


if __name__=="__main__":
    main()
