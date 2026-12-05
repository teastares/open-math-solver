# 第184轮证据与当前生产边界

[正式报告](report.md) · [得失分析](cost-analysis.md) · [来源与构建](build-proof.json) · [恢复证明](restoration-proof.json) · [下一轮只读假设](next-direction.md)

首批唯一546次已完成，门失败后没有反序或原500。报告及计划、原始输出和评分保留原字节；恢复发生在完整终态和离线复算之后。当前148份正式来源及标准C80恢复可信父版，候选未作为生产提速保留。

术语说明：原report.md首段将Entry称作“临时Entry”不准确；它实际保存在Normal::Impl::columns中，随Normal实例维护，区别于第183轮每次回代构造的临时RHS。这里更正解释，原报告不改写，数值与计时也不变。

证据包不含exe/obj；原件保留于本机，见local-binary-proof-inventory.json。候选148份完整快照位于source/；恢复父版由source-manifest.json的restored_source_sha256及上一轮完整归档绑定。本地source-restored/与candidate-source/是这些已验证文件的重复副本，未再次复制，原本地文件仍保留。

原公开校验器与leaf解析器未改；新工具首次自测曾因误用R182源清单字段名而失败，首版脚本、日志、结果保留。独立review生成器首次文本匹配断言失败由review.json说明，未虚构未捕获的原始stderr。前一手动生产同步任务的验证脚本问题属于其单独归档，不混作本轮数值失败。

plan.json与public/runs.jsonl采用固定mtime=0的gzip；archive-index.json逐对象记录存储路径及解压后SHA，索引不包含自身；manifest.json保护包内全部物理文件（自身除外）。所有程序运行和恢复后回归都有真实退出码；execution-terminal.json只是工具终态元数据，原进程命令/退出码以各stage-result.json及完整日志为准。
