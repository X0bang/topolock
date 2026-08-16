#!/usr/bin/env bash
# 可移植性自检：项目代码里不允许出现绝对路径字面量或项目目录名。
#
# 项目目录名带日期版本号，改名和复制是常态。任何写死的路径都会让脚本一搬就废。
# 路径一律从脚本自身位置推导（Python: paths.py；Bash: common.sh）。
#
# 手动跑：bash tools/check_portability.sh

source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/common.sh"

cd "${PROJECT_ROOT}"

fail=0

# 只扫**会被执行的东西**，排除第三方、产出和缓存目录。
#
# 为什么用 --include 限定扩展名而不是扫全部文件：`docs/` 和 `CLAUDE.md` 里
# **讨论**绝对路径是正当的 —— "禁止出现某某绝对路径"这句话本身就得举出那个路径，
# 把散文一起扫会让这项检查永远红着，红久了就没人看了。
# 文档写错一个路径只是文档过期，不会让脚本一搬就废 —— 这项检查针对的是后者。
EXCL=(
    --include=*.py
    --include=*.sh
    --include=*.lam
    --include=*.yaml
    --include=*.yml
    --exclude-dir=external
    --exclude-dir=outfile
    --exclude-dir=__pycache__
    --exclude-dir=.ipynb_checkpoints
    --exclude-dir=.git
)

check() {
    local pattern="$1" desc="$2"
    local hits
    hits="$(grep -rnE "${EXCL[@]}" "${pattern}" . 2>/dev/null || true)"
    if [[ -n "${hits}" ]]; then
        echo "FAIL: ${desc}"
        echo "${hits}" | sed 's/^/    /'
        fail=1
    else
        echo "ok:   ${desc}"
    fi
}

# 家目录字面量。用 ${HOME} 或从脚本位置推导，不要写死。
check '/home/[a-z]' 'no /home/<user> absolute path'

# 项目目录名。写进代码就意味着改名即挂。
check 'topoLock-v[0-9]' 'no project directory name literal'

# 其他常见的写死根路径
check '(^|[^A-Za-z_])/(data|scratch|mnt|work)/' 'no other absolute root path'

# notebook 单独查：只扫 cell 的 **source**，不扫 outputs。
#
# 上面那套 grep 对 .ipynb 用不了 —— 执行过的 notebook 会把 `print(PROJECT)` 的结果
# 存进 outputs，里面必然有绝对路径。那不是可移植性问题（输出本来就是那台机器上的
# 事实），把它算成 FAIL 只会逼人删掉输出，而带输出的 notebook 正是它的价值所在。
# 真正要守的是**代码**里不许有路径字面量。
echo
nb_hits="$("${LAMMPS_PY}" - <<'PY' 2>/dev/null || echo "SKIP"
import json, re, sys
from pathlib import Path

pat = re.compile(r"/home/[a-z]|topoLock-v[0-9]|(?:^|[^A-Za-z_])/(?:data|scratch|mnt|work)/")
bad = []
for nb in Path(".").rglob("*.ipynb"):
    if any(p in (".ipynb_checkpoints", "external", "outfile", ".git") for p in nb.parts):
        continue
    try:
        cells = json.loads(nb.read_text(encoding="utf-8")).get("cells", [])
    except Exception as exc:
        bad.append(f"{nb}: parse failed: {exc}")
        continue
    for i, c in enumerate(cells):
        if c.get("cell_type") != "code":
            continue          # markdown 里讨论路径是正当的，跟 docs/ 同理
        for ln, line in enumerate("".join(c.get("source", [])).splitlines(), 1):
            if pat.search(line):
                bad.append(f"{nb}: cell {i} line {ln}: {line.strip()}")
print("\n".join(bad))
PY
)"
if [[ "${nb_hits}" == "SKIP" ]]; then
    echo "skip: python unavailable, notebook scan skipped"
elif [[ -n "${nb_hits}" ]]; then
    echo "FAIL: absolute path literal in a notebook code cell"
    echo "${nb_hits}" | sed 's/^/    /'
    fail=1
else
    echo "ok:   no absolute path in notebook code cells"
fi

# 结构自检：每个**模拟步骤**都得有那四个子目录。
# 不用 `for d in [0-9][0-9]-*` 通配 —— 08-analysis/ 和 09-result/ 也是数字开头，
# 但它们不是模拟步骤（没有副本、没有 infile/），套这条规则会误报。
# 只遍历阶段表里的目录，"哪些算模拟步骤"就只有 paths.py 一个定义处。
echo
for s in baseline_repro twist_calibration h1_density exp2_ctd exp3_conformation exp4_mutants h2_rule; do
    d="$(stage_dirname "${s}")" || { fail=1; continue; }
    for sub in infile script outfile analysis; do
        if [[ ! -d "${d}/${sub}" ]]; then
            echo "FAIL: ${d}/ is missing ${sub}/"
            fail=1
        fi
    done
done

# 收尾目录单独查
for d in 08-analysis 09-result; do
    [[ -d "${d}" ]] || { echo "FAIL: missing ${d}/"; fail=1; }
done
[[ -d 08-analysis/script ]] || { echo "FAIL: 08-analysis/ is missing script/"; fail=1; }

# 阶段表的**三方**对齐：paths.py（权威）== common.sh（镜像）== 磁盘上真实存在的目录。
# 只比对前两张表是不够的 —— 两处同时改错（例如都写成 99-ghost）仍然"一致"，
# 但指向的目录根本不存在，跑起来会静默新建一个空目录。第三方必须是磁盘。
py_dirs="$("${LAMMPS_PY}" -c \
    'import topolock.paths as p; print(" ".join(sorted(p.STAGE_DIRS.values())))' 2>/dev/null \
    || echo "SKIP")"

sh_dirs=""
for s in baseline_repro twist_calibration h1_density exp2_ctd exp3_conformation exp4_mutants h2_rule; do
    sh_dirs+="$(stage_dirname "${s}") "
done
sh_dirs="$(echo ${sh_dirs} | tr ' ' '\n' | sort | tr '\n' ' ' | sed 's/ $//')"

if [[ "${py_dirs}" == "SKIP" ]]; then
    echo "skip: cannot import topolock, paths.py/common.sh consistency check skipped"
    check_dirs="${sh_dirs}"          # 退而求其次，至少校验 bash 侧那张表
else
    if [[ "${py_dirs}" == "${sh_dirs}" ]]; then
        echo "ok:   stage tables in paths.py and common.sh agree"
    else
        echo "FAIL: stage tables disagree"
        echo "    paths.py : ${py_dirs}"
        echo "    common.sh: ${sh_dirs}"
        fail=1
    fi
    check_dirs="${py_dirs}"
fi

# 表里每个目录名都必须在 PROJECT_ROOT 下真实存在，且是目录
missing=""
for d in ${check_dirs}; do
    [[ -d "${PROJECT_ROOT}/${d}" ]] || missing+="${d} "
done
if [[ -n "${missing}" ]]; then
    echo "FAIL: stage table directories not present on disk: ${missing% }"
    echo "    every directory in the table must exist under ${PROJECT_ROOT}"
    fail=1
else
    echo "ok:   every stage table directory exists on disk"
fi

if [[ ${fail} -ne 0 ]]; then
    echo
    echo "portability check FAILED"
    exit 1
fi

echo
echo "portability check passed"
