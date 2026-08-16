#!/usr/bin/env bash
# 所有 bash 入口脚本 source 这个文件取路径和环境。
# 路径全部从脚本自身位置推导 —— 目录改名或整体搬移后照常可用。
#
# 本文件位置：<project>/tools/common.sh

set -euo pipefail

TOOLS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${TOOLS_DIR}/.." && pwd)"

LIB_DIR="${PROJECT_ROOT}/lib"
TESTS_DIR="${LIB_DIR}/tests"
FORCEFIELD_DIR="${PROJECT_ROOT}/forcefield"
EXTERNAL_DIR="${PROJECT_ROOT}/external"
DOCS_DIR="${PROJECT_ROOT}/docs"

# 08/09 不是模拟步骤（没有 LAMMPS 运行、没有副本、没有 infile/），
# 所以不进阶段表，各给一个常量。名字带 CROSS_ 是为了跟某个步骤**自己**的
# analysis/ 区分开 —— 一个是全局合并，一个是步骤内部。
CROSS_ANALYSIS_DIR="${PROJECT_ROOT}/08-analysis"
RESULT_DIR="${PROJECT_ROOT}/09-result"

export TOOLS_DIR PROJECT_ROOT LIB_DIR TESTS_DIR FORCEFIELD_DIR EXTERNAL_DIR DOCS_DIR
export CROSS_ANALYSIS_DIR RESULT_DIR
export PYTHONPATH="${LIB_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

# 阶段名 -> 目录名。**权威定义在 lib/topolock/paths.py 的 STAGE_DIRS**，
# 这里只是给 bash 用的一份镜像，改一处要同步另一处。
#
# ## 错误约定（这三个函数都遵守）
#
# 未知阶段名 -> 往 stderr 打一行 + **`return 1`**，且**不往 stdout 输出任何东西**。
# 不用 `die()`：这些函数几乎总是在命令替换 `$(...)` 里被调用，而命令替换跑在子
# shell 里，`die` 的 `exit` 只会杀掉那个子 shell，外层脚本照跑不误 —— 看着像
# "退出了"，其实没有。`return 1` 才能把失败状态交回给调用点。
#
# 调用方怎么才能真的停下（common.sh 已 `set -euo pipefail`，source 后对调用脚本生效）：
#
#     d=$(out_dir "$stage")          # ✅ 会停。赋值语句的退出码就是命令替换的退出码
#     d=$(out_dir "$stage") || die "阶段名有误: $stage"   # ✅ 更清楚，推荐
#     local d=$(out_dir "$stage")    # ❌ 不会停！`local` 自身成功，退出码被吞掉
#     echo "$(out_dir "$stage")"     # ❌ 不会停！`echo` 自身成功
#
# 用 `local` 时必须拆成两句：`local d; d=$(out_dir "$stage") || return 1`。
stage_dirname() {
    case "$1" in
        baseline_repro|01-baseline-repro)       echo "01-baseline-repro" ;;
        twist_calibration|02-twist-calibration) echo "02-twist-calibration" ;;
        h1_density|03-H1-density)               echo "03-H1-density" ;;
        exp2_ctd|04-exp2-ctd)                   echo "04-exp2-ctd" ;;
        exp3_conformation|05-exp3-conformation) echo "05-exp3-conformation" ;;
        exp4_mutants|06-exp4-mutants)           echo "06-exp4-mutants" ;;
        h2_rule|07-H2-rule)                     echo "07-H2-rule" ;;
        *) echo "unknown stage: $1 (valid: baseline_repro twist_calibration h1_density exp2_ctd exp3_conformation exp4_mutants h2_rule, or the matching directory name)" >&2
           return 1 ;;
    esac
}

stage_dir() {
    local d
    d="$(stage_dirname "$1")" || return 1
    echo "${PROJECT_ROOT}/${d}"
}

# 轨迹动辄几十 GB。设了 TOPOLOCK_OUT 就把产出搬到别的盘，不必改代码。
# 与 paths.outfile_dir() 的差别：Python 侧还认旧名 TOPOLOCK_RUNS，bash 侧只认
# TOPOLOCK_OUT（新脚本一律用新名，不必再引入旧名）。
out_dir() {
    local d
    d="$(stage_dirname "$1")" || return 1
    if [[ -n "${TOPOLOCK_OUT:-}" ]]; then
        echo "${TOPOLOCK_OUT}/${d}"
    else
        echo "${PROJECT_ROOT}/${d}/outfile"
    fi
}

export -f stage_dirname stage_dir out_dir

# conda 环境。用绝对路径是因为它们不属于本项目、跟着这台机器走；
# 换机器只需要改这两行，或者事先导出同名环境变量覆盖。
LAMMPS_ENV="${TOPOLOCK_LAMMPS_ENV:-${HOME}/miniforge3/envs/lammps}"
ANALYSIS_ENV="${TOPOLOCK_ANALYSIS_ENV:-${HOME}/miniforge3/envs/md_analysis}"
export LAMMPS_ENV ANALYSIS_ENV

LAMMPS_PY="${LAMMPS_ENV}/bin/python"
ANALYSIS_PY="${ANALYSIS_ENV}/bin/python"
export LAMMPS_PY ANALYSIS_PY

# pythonknot：结型判定的第二个独立实现（与 KymoKnot 交叉验证），只装分析环境。
#
# **钉版本，不要用浮动版本。** 判型结果依赖两样我们无法复原的东西：wheel 里打包的
# Alexander 素结表，以及 Rust 后端的实现（源码不公开，上游 .gitmodules 指向作者
# 机器上的本地路径）。换个版本 = 换了判据，而且换得静默。
: "${PYTHONKNOT_VERSION:=0.2.0}"
export PYTHONKNOT_VERSION

# 这是 13 人共享的机器，32 物理核（nproc 报 64 是含 SMT，数值负载开满是负收益）。
# 并发副本数上限留余量。
#
# 🔴 2026-08-15 用户把上限从 16 改成 24。**这里是执行点** —— 两个派发器
# （run_h1_density.py / run_exp2_ctd.py）都读这个环境变量，只改文档不改这里
# 等于没改。
#
# ⚠️ 24 并发不等于 24 倍吞吐：实测单核 4586 步/秒，16 并发只剩约 1084 步/秒/进程，
# 争的是内存带宽和 L3。24 换的是墙钟，不是总机时。别人在跑东西时仍要让余量 ——
# 派发前先看 `uptime` / `free -g`。
: "${TOPOLOCK_MAX_JOBS:=24}"
export TOPOLOCK_MAX_JOBS

die() { echo "ERROR: $*" >&2; exit 1; }
