#!/usr/bin/env bash
# 拉取并编译第三方代码。只读复用，不改上游源码 —— 需要改动的一律在 lib/topolock/ 里包一层。
#
#   topo2-lammps-implementation  NAR 2022 的 topo II 实现 + 打结平衡构型
#                                （PNAS 2019 那篇没有公开代码，别去找）
#   KymoKnot                     结型识别与结区定位，自带 qhull
#
# 编译量很小：KymoKnot 是纯 C + bundled qhull，单核几秒。不需要重编 LAMMPS。
#
# 落地位置：<project>/external/，被 .gitignore 排除，不进版本库。

source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/common.sh"

mkdir -p "${EXTERNAL_DIR}"
cd "${EXTERNAL_DIR}"

TOPO2_URL="https://git.ecdf.ed.ac.uk/ygutier2/topo2-lammps-implementation.git"
KYMO_URL="https://github.com/luca-tubiana/KymoKnot.git"

if [[ ! -d topo2-lammps-implementation ]]; then
    echo ">>> clone topo2-lammps-implementation"
    git clone --depth 1 "${TOPO2_URL}"
else
    echo ">>> topo2-lammps-implementation already present, skipping"
fi

if [[ ! -d KymoKnot ]]; then
    echo ">>> clone KymoKnot"
    git clone --depth 1 "${KYMO_URL}"
else
    echo ">>> KymoKnot already present, skipping"
fi

echo ">>> build KymoKnot"
# 编译中途 qhull 会打印 "QH6075 qhull input error"，那是 qhull 自己 Makefile
# 的 smoketest（`-bin/rbox ... | bin/qhull Tv`，前缀 - 让 make 忽略失败），
# 不影响产物。看到 "Error (ignored)" 不用管。
make -C KymoKnot

for b in KymoKnot/KymoKnot_ring.x KymoKnot/KymoKnot_linear.x KymoKnot/K_close.x; do
    [[ -x "${b}" ]] || die "missing KymoKnot build product: ${b}"
done

echo ">>> self-check: running the bundled KymoKnot ring example"
# -m 200 是必须的：KymoKnot 默认 -m 1000 会分配约 1.75 GB 与链长无关的固定内存，
# 在这台 31 GB 的共享机器上多开几路就会打死。200 的输出与 1000 逐字节相同。
# 结果写文件不写 stdout，所以只看退出码 + 产物。
_selfcheck="$(mktemp -d)"
trap 'rm -rf "${_selfcheck}"' EXIT
cp KymoKnot/example_configurations/ring/structures_P05L_first_10.dat "${_selfcheck}/"
( cd "${_selfcheck}" \
    && "${EXTERNAL_DIR}/KymoKnot/KymoKnot_ring.x" -b -m 200 -r 12345 \
         structures_P05L_first_10.dat >/dev/null ) \
    || die "KymoKnot self-check failed"
ls "${_selfcheck}" | sed 's/^/    /'

# --- 分析侧 Python 依赖：pythonknot -------------------------------------------
#
# 结型判定的**第二个独立实现**，与 KymoKnot 交叉验证用。装在分析环境，不装进
# lammps 环境 —— 判型属于分析侧，而且 lib/topolock/knots_pk.py 的 import 是软失败，
# MD 侧没有它也照常跑。
#
# 为什么必须装：两者独立到骨子里（不同语言、两点求值 vs 完整多项式、不同查表、
# 不同闭合、不同结区搜索），所以"两边逐帧一致"是有信息量的。实测 C-1e8x8 批次
# 1616 帧 100% 一致。而且它比 KymoKnot 快约 10^3 倍，第二判据几乎不要钱。
#
# ⚠️ 版本要钉住并记进结果：Rust 后端源码不公开（上游 .gitmodules 指向作者机器上
# 的本地路径），我们无法从源码复原任一版本的行为。判型还依赖 wheel 里打包的那份
# Alexander 表。所以"哪个版本判的"必须落盘 —— knots_pk.version() 就是干这个的。
echo ">>> analysis-side python dep: pythonknot"
if [[ -x "${ANALYSIS_PY}" ]]; then
    if "${ANALYSIS_PY}" -c "import pythonknot" 2>/dev/null; then
        echo "    already installed: $("${ANALYSIS_PY}" -c \
            'from importlib.metadata import version; print(version("pythonknot"))')"
    else
        "${ANALYSIS_PY}" -m pip install --quiet "pythonknot==${PYTHONKNOT_VERSION}" \
            || die "pythonknot install failed"
        echo "    installed ${PYTHONKNOT_VERSION}"
    fi
    "${ANALYSIS_PY}" -c "
import numpy as np, pythonknot.alexander_poly as ap
# 一个显式的三叶结：用 (2,3) 环面结的参数式采样，判型必须是 3_1。
# 不依赖任何数据文件，所以这条自检在任何机器上都成立。
t = np.linspace(0, 2*np.pi, 200, endpoint=False)
xyz = np.stack([np.sin(t)+2*np.sin(2*t), np.cos(t)-2*np.cos(2*t), -np.sin(3*t)], axis=1)
got = ap.knot_type(np.ascontiguousarray(xyz[None], dtype=np.float64), chain_type='ring')[0]
assert got == '3_1', f'trefoil self-check failed: got {got!r}, expected 3_1'
print('    self-check: parametric trefoil -> 3_1  ok')
" || die "pythonknot self-check failed"
else
    echo "    skipped: analysis env not found at ${ANALYSIS_PY}"
fi

echo ">>> setup complete"
