# 第183轮Normal临时存储离线复核

停止把持久workspace或未初始化scratch列为下一优先性能候选，转查更广热点。本次gross观测窗口太小；这不是对未观测净收益的精确估计。

只读复算既有91条记录，新增求解0次、编译0次。91条质量/侧文件通过，90模型实际经过Normal；各侧文件SHA与原始行内副本逐一吻合，三个历史各91对照的既有summary无差异。

LD和double各6390次实际分配及释放，各累计5,142,475元素。逻辑载荷、请求及UCRT块累计数在本批均为123,419,400字节；三者仍是不同口径，不能解释为RSS或带宽。两个目标对象联合存活峰值为0～87,768字节；90个参与模型为48～87,768字节。

LD构造窗口7.5893毫秒，double构造窗口1.4010毫秒；两者包含的malloc窗口合计1.8096毫秒，不能再次相加。目标free窗口合计1.3746毫秒。构造加free共10.3649毫秒，相对于同场数值8.5582158秒为0.1211105%。构造窗口减malloc窗口不能命名为纯初始化或归零；free窗口也不是完整C++析构成本。

全部91进程QPC频率均为10MHz，即每tick100纳秒。257×91=23,387个原顺序校准区间独立重算：19,707个0tick、3,680个1tick，最大1tick。校准不能代表全部hook、错误状态保护、msize和记录成本。

构造和free共25,560个计时窗口；若仅按每窗口最多一个tick的量化偏差估量，为2.556毫秒，约为gross窗口的24.66%。全部构造/嵌套malloc/free共38,340窗口相应为3.834毫秒；该数也不能与gross相加。此量级不是对未观测程序的严格误差或收益界，未覆盖调度、代码布局和仪表扰动。

本次未采用旧轮阶段profile作同时期分母，也未由累计payload推断硬件原因。计数、逐模型范围、原始校准分布和来源绑定见[机器结果](analyze-storage.json)，可由[脚本](analyze-storage.py)重算。

来源SHA-256：

- raw：`4e60acd5a2428880b0e930dc053a5b0532840c7bec6cfa402b1549f6901948dc`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r183-20261120\observation\runs.jsonl`

- summary：`ec4ce1000842afb69874a5615782bf7cc3fd6599c88cd7499d2f5800c2fd98da`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r183-20261120\observation\summary.json`

- plan：`dc1acb71b0e1dbfb23d718afd64ad636a799701bb9e2a7eceda2c21adffd536b`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r183-20261120\plan.json`

- native_test_log：`99efabcb6f28e52cfc08d6378cfbd9dcb1a39703ae5f81bcf759a70aca134d4b`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r183-20261120\ctest-detail.log`

- machine_proof：`da695edebd254bdbe2b40bc436bd821a8bd9d9fc6eb3d914d0210930fe9c3ff5`；`C:\Users\ADMIN\AppData\Local\Temp\solver-r183-20261120\machine-zero-default-proof.json`
