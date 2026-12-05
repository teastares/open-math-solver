# 继续实验前的生产 C++ 收口

当前正式来源恢复到 R185 的 148 项已验收身份，默认编译图没有实验目录数值实现。已采用优化、实际构建与发行身份见 [最终状态](production/final-state.json) 和 [完整验证](production/validation.json)。

本次正常 Release 重建一次、CTest 一次，25/25 通过；标准入口和重建件各调用三个基本夹具，完整非计时报告及 stderr 相同。重建件与可信标准程序仅两个解析出的 PE 时间戳字段中 8 个实际字节不同，标准入口已恢复可信 C80。没有新增公开 LP 性能运行，没有产生速度结论。

R186 逐行约化候选尚未通过 91 模型成本门，已保存并隔离，既不归为有效提速，也不记为性能失败。候选完整源码、先前构建/回归/夹具及纯数据准备均按原字节保留在 pending-r186 的 gzip 文件内。[候选状态](pending-status.json) · [恢复差异](production/production-restore.patch)

核对包装器首次误改本机 CTest 成功摘要文本，仅读取断言失败；按原日志修正后完成剩余核验，没有重跑构建或回归。[全部核验尝试](production/verification-attempts.json)

[逻辑存储索引](archive-index.json) · [全部物理文件校验](manifest.json)。压缩文件为标准 gzip，解压后散列与逻辑索引相符。二进制不打入证据包，本机原件路径及 SHA 保留在来源和候选状态中；历史冻结记录没有修改。
