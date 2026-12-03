#include "solver/detail/normal_factor_observation.hpp"
#include "solver/detail/normal_cholesky.hpp"
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {
namespace obs = solver::detail::normal_factor_observation;
using obs::FactorScope;
using obs::PhaseScope;
using obs::Phase;
using obs::Route;
using solver::detail::NormalCholesky;
using solver::detail::NormalCholeskyKernel;
using Index = std::int64_t;
std::uint64_t groups = 0, checks = 0, actual_factors = 0;
thread_local std::uint64_t fake_tick = 0;
void require(bool value, const char* message) {
  ++checks; if (!value) throw std::runtime_error(message);
}
std::uint64_t fake_now() noexcept { const auto value=fake_tick; fake_tick+=10; return value; }
std::uint64_t backward_now() noexcept { return fake_tick--; }
void reset(std::size_t limit=obs::record_capacity) {
  require(obs::reset_for_test(limit), "复位不得抹去活动观测");
}
void balanced(bool complete=true) {
  const auto view=obs::snapshot(); const auto& s=view.statistics;
  require(s.coverage_complete==complete, "覆盖状态须保留真实错误");
  require(s.calls==s.closed && s.closed==s.successful+s.rejected+s.unwound &&
      !s.active_factors && !s.active_phases && !s.active_blas, "分解退出及活动账本须守恒");
  std::uint64_t phase_calls=0, kernel_calls=0;
  for (const auto& phase:s.phases) {
    require(phase.calls==phase.closed && phase.closed==phase.explicit_finish+phase.scope_exit+phase.unwound &&
        phase.active==0 && phase.maximum_ticks<=phase.total_ticks, "阶段须按显式、普通及异常关闭守恒");
    phase_calls+=phase.calls;
  }
  for (const auto& kernel:s.kernels) {
    require(kernel.started==kernel.closed && kernel.maximum_ticks<=kernel.total_ticks, "完整BLAS窗必须闭合");
    kernel_calls+=kernel.started;
  }
  require(s.clock_reads==2*(phase_calls+kernel_calls), "每个完整阶段和BLAS窗只在首尾读钟");
  for (const auto& r:view.records) {
    require(r.closed && r.success==(!r.unwound && r.valid_on_exit), "成功仅取退出valid且非异常");
    require(r.phases[0].calls==1 && r.phases[0].closed==1, "每条分解记录须含完整外层窗");
    std::uint64_t blas=0;
    for (const auto& k:r.kernels) blas+=k.total_ticks;
    const auto numeric=r.phases[static_cast<std::size_t>(Phase::cholmod_numeric)].total_ticks;
    const auto adapter=r.phases[static_cast<std::size_t>(Phase::cholmod_adapter)].total_ticks;
    require(blas<=numeric && numeric<=adapter && adapter<=r.phases[0].total_ticks,
        "BLAS、numeric、adapter和factor为包含窗，不可重复相加");
  }
}
void fake_full_factor() {
  reset(); fake_tick=0; obs::set_clock_for_test(fake_now); bool valid=false;
  errno=ERANGE; SetLastError(0x12345);
  {
    FactorScope factor(Route::rectangular_aat,7,3,4,&valid);
    { PhaseScope prepare(Phase::input_prepare); prepare.finish(); }
    { PhaseScope assembly(Phase::assembly); assembly.finish(); }
    {
      PhaseScope adapter(Phase::cholmod_adapter);
      {
        PhaseScope numeric(Phase::cholmod_numeric);
        solver_normal_factor_observation_worker_enter();
        constexpr std::array<int,4> ids{0,4,8,12};
        for (const auto id:ids) {
          solver_normal_factor_observation_blas_begin(id,3,2,0,3,2,0);
          solver_normal_factor_observation_blas_end(id);
        }
        numeric.finish(); obs::numeric_result(1,0,3,3,true,{1,1,1,1});
      }
      { PhaseScope check(Phase::factor_check); check.finish(); }
      adapter.finish();
    }
    valid=true;
    require(errno==ERANGE && GetLastError()==0x12345, "全部探针须保留errno和Windows错误状态");
  }
  require(errno==ERANGE && GetLastError()==0x12345, "分解析构同样须保留错误状态");
  balanced(); const auto view=obs::snapshot(); const auto& r=view.records[0];
  require(view.statistics.successful==1 && !r.valid_on_entry && r.valid_on_exit && r.common_attempts_valid,
      "新分解成功与Common计数有效性须独立记录");
  require(r.raw_return==1 && r.status==0 && r.minor==3 && r.n==3 && r.blas_ok &&
      r.worker_entries==1 && r.numeric_results==1, "不得替换原CHOLMOD返回及整数计数");
  for (std::size_t k=0;k<4;++k) {
    require(r.common_attempts[k]==1 && r.kernels[k].started==1 && r.kernels[k].total_ticks==10,
        "四核尝试、实际调用窗和整数计时须对应");
    require(view.statistics.shapes[k].max_dimension_buckets[2]==1,
        "原tuple最大尺寸3应进入bit_width2桶");
  }
  ++groups;
}
void rejected_repeated_and_unentered() {
  reset(); bool valid=true;
  {
    FactorScope factor(Route::rectangular_aat,2,1,1,&valid); valid=false;
    { PhaseScope adapter(Phase::cholmod_adapter); PhaseScope numeric(Phase::cholmod_numeric);
      solver_normal_factor_observation_worker_enter(); numeric.finish();
      obs::numeric_result(0,-4,0,1,false,{2,3,4,5}); adapter.finish(); }
  }
  { FactorScope factor(Route::rectangular_aat,2,1,1,&valid);
    PhaseScope adapter(Phase::cholmod_adapter); PhaseScope numeric(Phase::cholmod_numeric);
    solver_normal_factor_observation_worker_enter(); numeric.finish();
    obs::numeric_result(1,0,1,1,true,{0,0,0,0}); adapter.finish(); valid=true;
  }
  { FactorScope factor(Route::rectangular_aat,2,1,1,&valid); valid=false;
    obs::numeric_result(0,-1,0,1,false,{99,99,99,99}); }
  { FactorScope factor(Route::cholmod_symmetric,2,1,1,&valid);
    obs::numeric_result(1,0,1,1,true,{77,77,77,77}); valid=true; }
  balanced(); const auto view=obs::snapshot();
  require(view.statistics.rejected==2 && view.statistics.successful==2 && view.records[0].valid_on_entry &&
      !view.records[0].success, "旧valid为真不能把后来拒绝伪装成功");
  require(view.records[0].common_attempts[3]==5 && view.records[1].common_attempts==std::array<std::uint64_t,4>{},
      "每次分解的Common计数不得继承上一轮");
  require(!view.records[2].common_attempts_valid && !view.records[3].common_attempts_valid &&
      view.records[2].common_attempts==std::array<std::uint64_t,4>{} &&
      view.records[3].common_attempts==std::array<std::uint64_t,4>{}, "无worker及非AAT不得报告残留Common计数");
  ++groups;
}
void exceptions_and_finished_window() {
  reset(); bool valid=true;
  try { FactorScope factor(Route::eigen,1,1,0,&valid); valid=false;
    PhaseScope assembly(Phase::assembly); throw std::runtime_error("预算异常");
  } catch (const std::runtime_error&) {}
  balanced(); auto view=obs::snapshot();
  require(view.statistics.unwound==1 && view.statistics.rejected==0 &&
      view.records[0].phases[static_cast<std::size_t>(Phase::assembly)].unwound==1,
      "异常须保留原异常分类而非正常拒绝");
  reset();
  try { FactorScope factor(Route::eigen,1,1,0,&valid); PhaseScope prepare(Phase::input_prepare);
    prepare.finish(); throw std::runtime_error("后续异常");
  } catch (const std::runtime_error&) {}
  balanced(); view=obs::snapshot();
  require(view.statistics.phases[1].explicit_finish==1 && view.statistics.phases[1].unwound==0,
      "已闭合窗口不得因后续异常重记失败");
  ++groups;
}
void capacity_nesting_and_reset() {
  reset(1); bool valid=true;
  { FactorScope factor(Route::eigen,1,1,0,&valid); }
  { FactorScope factor(Route::eigen,1,1,0,&valid); }
  balanced(false); auto s=obs::snapshot();
  require(s.statistics.calls==2 && s.statistics.recorded==1 && s.records.size()==1 &&
      s.statistics.capacity_rejections==1, "容量耗尽仍记录全局调用和真实缺覆盖");
  reset();
  { FactorScope factor(Route::eigen,1,1,0,&valid);
    require(!obs::reset_for_test(), "活动分解期间不得清零"); }
  balanced(false); require(obs::snapshot().statistics.reset_rejections==1, "复位拒绝须保存");
  reset();
  { FactorScope outer(Route::eigen,1,1,0,&valid); FactorScope inner(Route::eigen,1,1,0,&valid); }
  balanced(false); require(obs::snapshot().statistics.nesting_errors>0, "重入分解须明确缺覆盖");
  ++groups;
}
void phase_and_blas_contracts() {
  reset(); bool valid=true;
  { FactorScope factor(Route::rectangular_aat,1,1,1,&valid);
    PhaseScope adapter(Phase::cholmod_adapter); PhaseScope numeric(Phase::cholmod_numeric);
    const auto before=obs::snapshot().statistics.clock_reads;
    adapter.finish();
    require(obs::snapshot().statistics.clock_reads==before && obs::snapshot().statistics.phases[3].closed==0,
        "错序finish不得读钟或提交closed");
    solver_normal_factor_observation_worker_enter();
    solver_normal_factor_observation_blas_begin(0,1,1,0,1,1,0);
    solver_normal_factor_observation_blas_begin(4,1,1,1,1,1,1);
    solver_normal_factor_observation_blas_end(4);
    solver_normal_factor_observation_blas_end(0);
    numeric.finish(); obs::numeric_result(1,0,1,1,true,{1,0,0,0}); adapter.finish();
  }
  balanced(false); require(obs::snapshot().statistics.nesting_errors>=2 &&
      obs::snapshot().statistics.contract_errors==1, "错序阶段及重叠、错核BLAS须完整留错");
  reset();
  { FactorScope factor(Route::eigen,1,1,1,&valid); PhaseScope prepare(Phase::input_prepare);
    PhaseScope invalid(Phase::assembly); prepare.finish(); }
  balanced(false); require(obs::snapshot().statistics.phases[2].calls==0, "非法重叠不能成为独占阶段样本");
  reset(); solver_normal_factor_observation_worker_enter();
  require(!obs::snapshot().statistics.coverage_complete && obs::snapshot().statistics.out_of_scope_events==1,
      "脱离分解的worker事件不能静默忽略");
  reset();
  { FactorScope factor(Route::rectangular_aat,1,1,1,&valid);
    PhaseScope adapter(Phase::cholmod_adapter); PhaseScope numeric(Phase::cholmod_numeric);
    solver_normal_factor_observation_worker_enter(); numeric.finish();
    obs::numeric_result(1,0,1,1,true,{}); obs::numeric_result(1,0,1,1,true,{}); adapter.finish(); }
  balanced(false); require(obs::snapshot().statistics.contract_errors==1, "重复结果不能覆盖冒充一个真实attempt");
  ++groups;
}
void clocks_and_shape_slots() {
  reset(); fake_tick=100; obs::set_clock_for_test(backward_now); bool valid=true;
  { FactorScope factor(Route::eigen,0,0,0,&valid); }
  balanced(false); require(obs::snapshot().statistics.clock_failures==1 &&
      obs::snapshot().records[0].phases[0].total_ticks==0, "倒退钟不能下溢为巨大时间");
  reset(); fake_tick=0; obs::set_clock_for_test(fake_now);
  const auto calibration=obs::calibrate_clock();
  require(calibration.complete && calibration.samples==257 && calibration.clock_reads==514 &&
      calibration.minimum_ticks==10 && calibration.maximum_ticks==10 && obs::snapshot().statistics.clock_reads==0,
      "257原样校准必须独立于求解账本且不扣时间");
  require(std::all_of(calibration.raw_intervals_ticks.begin(),calibration.raw_intervals_ticks.end(),
      [](auto x){return x==10;}), "原始校准必须保留全部采样");
  obs::set_clock_for_test(nullptr); const auto real=obs::calibrate_clock(); auto sorted=real.raw_intervals_ticks;
  std::sort(sorted.begin(),sorted.end());
  require(real.complete && real.frequency>0 && real.minimum_ticks==sorted[0] && real.median_ticks==sorted[128] &&
      real.p90_ticks==sorted[230] && real.p99_ticks==sorted[253] && real.maximum_ticks==sorted[256],
      "真实校准摘要须可由原257项重算");
  reset();
  { FactorScope factor(Route::rectangular_aat,1,1,1,&valid);
    PhaseScope adapter(Phase::cholmod_adapter); PhaseScope numeric(Phase::cholmod_numeric);
    solver_normal_factor_observation_worker_enter();
    solver_normal_factor_observation_blas_begin(8,0,0,0,0,0,0);
    solver_normal_factor_observation_blas_end(8); numeric.finish();
    obs::numeric_result(1,0,0,0,true,{0,0,1,0}); adapter.finish(); }
  balanced(); require(obs::snapshot().statistics.shapes[2].max_dimension_buckets[0]==1,
      "上游未用的零槽及零规模必须原样保留");
  ++groups;
}
void thread_isolation() {
  reset(); bool thread_ok=false;
  std::thread worker([&] {
    obs::reset_for_test(); fake_tick=0; obs::set_clock_for_test(fake_now); bool valid=true;
    { FactorScope factor(Route::eigen,1,1,0,&valid); }
    const auto value=obs::snapshot(); thread_ok=value.statistics.calls==1 && value.records.size()==1 &&
        value.statistics.coverage_complete && value.statistics.closed==1;
  }); worker.join();
  require(thread_ok && obs::snapshot().statistics.calls==0 && obs::snapshot().records.empty(),
      "记录与时钟必须按线程隔离，不相互清零或拼接");
  ++groups;
}
struct Model {
  std::vector<Index> starts{0}, rows;
  std::vector<double> values;
  std::vector<std::int8_t> signs;
};
Model tiny() { return {{0,1,3,5},{0,0,1,0,2},{3,2,-5,4,-7},{1,-1,-1}}; }
Model grid(int width) {
  const Index dual=width*width; std::vector<std::pair<Index,Index>> edges;
  for (Index r=0;r<width;++r) for(Index c=0;c<width;++c) {
    const Index q=r*width+c; if(c+1<width) edges.emplace_back(q,q+1); if(r+1<width) edges.emplace_back(q,q+width);
  }
  const Index primal=static_cast<Index>(edges.size()); Model m;
  m.signs.assign(static_cast<std::size_t>(primal+dual),-1);
  std::vector<std::vector<std::pair<Index,double>>> entries(static_cast<std::size_t>(dual));
  for(Index p=0;p<primal;++p) {
    m.signs[p]=1; m.rows.push_back(p);m.values.push_back(2);m.starts.push_back(m.rows.size());
    entries[edges[p].first].emplace_back(p,.25); entries[edges[p].second].emplace_back(p,-.25);
  }
  for(Index d=0;d<dual;++d) {
    for(const auto& [p,x]:entries[d]) {m.rows.push_back(p);m.values.push_back(x);}
    m.rows.push_back(primal+d);m.values.push_back(-2);m.starts.push_back(m.rows.size());
  }
  return m;
}
void solve_known(NormalCholesky& factor,const Model& m) {
  std::vector<double> expected(m.signs.size()),rhs(m.signs.size());
  for(std::size_t i=0;i<expected.size();++i) expected[i]=(static_cast<int>(i%7)-3)/8.0;
  for(std::size_t c=0;c<expected.size();++c) for(Index j=m.starts[c];j<m.starts[c+1];++j) {
    const auto row=static_cast<std::size_t>(m.rows[j]); rhs[row]+=m.values[j]*expected[c];
    if(row!=c) rhs[c]+=m.values[j]*expected[row];
  }
  require(factor.solve(rhs), "观测不得破坏真实Normal回代");
  for(std::size_t i=0;i<rhs.size();++i) require(std::abs(rhs[i]-expected[i])<1e-10, "真实KKT方向须保持已知解");
}
void real_small_and_repeat() {
  const auto m=tiny(); NormalCholesky factor(m.signs.size(),m.starts,m.rows,m.signs,{},false,false,0,
      NormalCholeskyKernel::cholmod_supernodal_aat);
  reset(); require(factor.factor(m.values), "小SPD正规方程应成功");++actual_factors; solve_known(factor,m);
  require(factor.factor(m.values), "同一Normal重复分解应成功");++actual_factors;
  balanced(); const auto view=obs::snapshot();
  require(view.records.size()==2 && view.records[0].common_attempts_valid && view.records[1].common_attempts_valid &&
      view.records[0].common_attempts==view.records[1].common_attempts &&
      view.records[1].valid_on_entry && view.records[1].success, "真实重复worker必须清零Common而非累加旧值");
  for(const auto& r:view.records) for(std::size_t k=0;k<4;++k)
    require(r.common_attempts[k]==r.kernels[k].started && r.kernels[k].started==r.kernels[k].closed,
        "真实成功Common attempts必须对应四核实际宏尝试窗");
  ++groups;
}
void real_reject() {
  const auto m=tiny(); NormalCholesky factor(m.signs.size(),m.starts,m.rows,m.signs,{},false,false,0,
      NormalCholeskyKernel::cholmod_supernodal_aat);
  auto invalid=m.values;invalid[0]=std::numeric_limits<double>::quiet_NaN(); reset();
  require(!factor.factor(invalid), "原NaN拒绝不得改变");++actual_factors;
  balanced(); const auto r=obs::snapshot().records[0];
  require(!r.success && !r.valid_on_exit && !r.result_recorded && r.worker_entries==0 &&
      !r.common_attempts_valid, "worker前拒绝不得捏造CHOLMOD尝试或旧Common计数");
  ++groups;
}
void real_budget_and_retry() {
  const auto m=tiny(); NormalCholesky factor(m.signs.size(),m.starts,m.rows,m.signs,{},false,false,0,
      NormalCholeskyKernel::cholmod_supernodal_aat);
  reset(); bool stopped=false;
  try { factor.factor(m.values,[] {throw std::runtime_error("原预算中断");}); }
  catch(const std::runtime_error& error) {stopped=std::string(error.what())=="原预算中断";}
  ++actual_factors; require(stopped,"预算异常必须原样传播");balanced();
  require(obs::snapshot().records[0].unwound,"实际预算中断必须按异常关闭外层");
  require(factor.factor(m.values),"原失败后同点完整重试仍须成功");++actual_factors;
  balanced();solve_known(factor,m);++groups;
}
void real_symmetric() {
  const auto m=tiny(); NormalCholesky factor(m.signs.size(),m.starts,m.rows,m.signs,{},false,false,0,
      NormalCholeskyKernel::cholmod_supernodal);
  reset(); require(factor.factor(m.values),"普通对称CHOLMOD应保持原分解");++actual_factors;balanced();
  const auto r=obs::snapshot().records[0]; require(r.route==Route::cholmod_symmetric && r.result_recorded &&
      !r.common_attempts_valid && r.worker_entries==0, "未接私有worker的路径必须明确Common不可用");
  solve_known(factor,m);++groups;
}
void real_sparse_grid_four_kernels() {
  const auto m=grid(32); NormalCholesky factor(m.signs.size(),m.starts,m.rows,m.signs,{},false,false,0,
      NormalCholeskyKernel::cholmod_supernodal_aat);
  reset();require(factor.factor(m.values),"稀疏grid正规方程必须实际成功");++actual_factors;balanced();
  const auto view=obs::snapshot(); const auto& r=view.records[0];
  require(r.common_attempts_valid && r.minor==r.n && r.raw_return!=0 && r.blas_ok,"grid须保存真实成功状态");
  for(std::size_t k=0;k<4;++k) {
    require(r.kernels[k].started>0 && r.common_attempts[k]==r.kernels[k].started,
        "实际稀疏超节点grid必须触发四种BLAS宏并核原Common尝试");
    std::uint64_t shapes=0;for(const auto x:view.statistics.shapes[k].max_dimension_buckets) shapes+=x;
    require(shapes==r.kernels[k].started,"实际尺寸桶须完整覆盖每次宏尝试，不能按超节点去重");
  }
  solve_known(factor,m);++groups;
}
}
int main() {
  try {
    fake_full_factor();rejected_repeated_and_unentered();exceptions_and_finished_window();
    capacity_nesting_and_reset();phase_and_blas_contracts();clocks_and_shape_slots();thread_isolation();
    real_small_and_repeat();real_reject();real_budget_and_retry();real_symmetric();real_sparse_grid_four_kernels();
    std::cout<<"{\"passed\":true,\"groups\":"<<groups<<",\"checks\":"<<checks
      <<",\"actual_normal_factor_calls\":"<<actual_factors<<",\"public_lp_solves\":0,\"record_capacity\":"
      <<obs::record_capacity<<",\"sizeof_long_double\":"<<sizeof(long double)<<",\"sizeof_double\":"<<sizeof(double)<<"}\n";
    return 0;
  } catch(const std::exception& error) {
    std::cerr<<"normal_factor_observation: "<<error.what()<<'\n';return 1;
  }
}
