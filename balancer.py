"""
化学方程式配平器 — 基于线性代数（高斯-约当消元）求解配平系数

核心思想：
    配平化学方程式等价于求解一个齐次线性方程组。

    设反应物与生成物共 n 个物质，方程两边涉及 m 种元素。
    为每个物质设一个未知系数 x_j（j = 1..n），
    对每种元素 i 列一条守恒方程：

        Σ 反应物中元素 i 的原子数·x_j  =  Σ 生成物中元素 i 的原子数·x_j

    把生成物一侧移到左边，即得齐次方程组 A·x = 0，
    其中 A 是 m×n 的整数矩阵（反应物系数为正，生成物为负）。

    化学上合法的配平要求该方程组的解空间恰好是一维的（零度为 1），
    且这组解的所有分量同号 —— 同乘 -1 后即得到全正的整数系数。

    为保证精确性，全程使用 fractions.Fraction 做有理数运算，
    最后把分数解归一化为最小整数比。

示例：
    balance_equation("Fe + O2 → Fe2O3")  →  "4 Fe + 3 O2 → 2 Fe2O3"
"""

import re
from fractions import Fraction
from functools import reduce
from math import gcd

import parser as formula_parser

# 物质的状态符号：(s) 固态、(l) 液态、(g) 气态、(aq) 水溶液
_STATE_RE = re.compile(r'^(?P<formula>.+?)\((?P<state>s|l|g|aq)\)\s*$')

# 方程式中可接受的箭头/等号写法
_ARROW_RE = re.compile(r'→|->|=|⇌')


class BalanceError(ValueError):
    """方程式无法配平（或格式非法）时抛出。"""


def balance_equation(equation: str) -> str:
    """
    配平一条化学方程式，返回带最简整数系数的方程式字符串。

    参数:
        equation: 如 "Fe + O2 → Fe2O3"，箭头可用 →、->、=、⇌，
                  物质可带状态符号，如 "CaCO3(s) → CaO(s) + CO2(g)"

    返回:
        配平后的方程式字符串，如 "4 Fe + 3 O2 → 2 Fe2O3"

    异常:
        BalanceError: 方程式格式非法，或无法满足元素守恒（无法配平）
    """
    reactants, products = _split_equation(equation)
    # 每个物质解析出 (元素计数 dict, 状态符号或 None)
    parsed = ([_parse_species(sp) for sp in reactants],
              [_parse_species(sp) for sp in products])

    coeffs = _solve_coeffs(parsed)
    return _format_equation(reactants, products, coeffs)


# ── 方程式拆分 ────────────────────────────────────────────────


def _split_equation(equation: str) -> tuple[list[str], list[str]]:
    """
    把方程式按箭头拆成左右两侧的物质列表。

    返回:
        (反应物列表, 生成物列表)，元素均为原始文本（保留状态符号）

    异常:
        BalanceError: 没有箭头或箭头不止一个，或某一侧为空
    """
    sides = _ARROW_RE.split(equation)
    if len(sides) != 2:
        raise BalanceError(
            "方程式必须恰好包含一个箭头（→、-> 或 =），"
            f"当前输入: {equation!r}"
        )

    reactants = _split_species(sides[0])
    products = _split_species(sides[1])
    return reactants, products


def _split_species(side: str) -> list[str]:
    """按 + 拆分一侧的物质并去掉空项。分子式中不会出现 +，可放心拆分。"""
    items = [item.strip() for item in side.split('+')]
    items = [item for item in items if item]
    if not items:
        raise BalanceError("方程式某一侧为空，两侧都需要有物质")
    return items


def _parse_species(text: str) -> tuple[dict[str, int], str | None]:
    """
    解析单个物质，分离状态符号并统计原子个数。

    例:
        "CaCO3(s)"  → ({'Ca': 1, 'C': 1, 'O': 3}, 's')
        "O2"        → ({'O': 2}, None)

    异常:
        BalanceError: 分子式为空或解析失败
    """
    m = _STATE_RE.match(text)
    if m:
        formula, state = m.group('formula').strip(), m.group('state')
    else:
        formula, state = text.strip(), None

    try:
        counts = formula_parser.parse(formula)
    except ValueError as e:
        raise BalanceError(f"物质 {text!r} 解析失败: {e}") from e

    if not counts:
        raise BalanceError(f"物质 {text!r} 中没有可识别的元素")
    return counts, state


# ── 线性代数核心 ──────────────────────────────────────────────


def _build_matrix(parsed: tuple[list, list]) -> list[list[int]]:
    """
    构造配平方程组的系数矩阵 A（m 种元素 × n 个物质）。

    反应物的元素计数取正，生成物取负，使方程组化为 A·x = 0 的齐次形式。
    元素按在方程式中首次出现的顺序排列，保证结果可复现。
    """
    reactants, products = parsed

    elements: list[str] = []
    seen = set()
    for counts, _ in reactants + products:
        for elem in counts:
            if elem not in seen:
                seen.add(elem)
                elements.append(elem)

    matrix = []
    for elem in elements:
        row = [counts.get(elem, 0) for counts, _ in reactants]
        row += [-counts.get(elem, 0) for counts, _ in products]
        matrix.append(row)
    return matrix


def _null_vector(matrix: list[list[int]]) -> list[Fraction] | None:
    """
    对整数矩阵 A 做高斯-约当消元，求其零空间的基向量。

    化学配平要求解空间（零空间）恰好一维，因此：
      - 零度 != 1 时返回 None（方程无法唯一确定系数）；
      - 零度 == 1 时返回那个基向量（含自由变量取 1 的解）。

    消元全程使用 Fraction，避免浮点误差污染最终的整数系数。
    """
    if not matrix:
        return None
    m, n = len(matrix), len(matrix[0])
    # 拷贝为 Fraction 矩阵，避免修改入参
    M = [[Fraction(x) for x in row] for row in matrix]

    pivot_cols = []   # 依次记录每个主元所在的列号
    r = 0             # 当前主元行
    for c in range(n):
        if r >= m:
            break
        # 在当前列剩余的行中找第一个非零元，作为主元
        piv = next((i for i in range(r, m) if M[i][c] != 0), None)
        if piv is None:
            continue                      # 该列全零，是自由变量列
        M[r], M[piv] = M[piv], M[r]       # 换行，把主元移到对角位置

        # 主元行归一化：主元化为 1，便于直接回代
        M[r] = [x / M[r][c] for x in M[r]]

        # 高斯-约当消元：把该列其余所有行都消成 0
        for i in range(m):
            if i != r and M[i][c] != 0:
                factor = M[i][c]
                M[i] = [a - factor * b for a, b in zip(M[i], M[r])]

        pivot_cols.append(c)
        r += 1

    # 零度 = 未知数个数 - 主元个数；配平要求恰好等于 1
    if n - len(pivot_cols) != 1:
        return None

    # 唯一的自由变量取 1，其余主元变量由归一化后的行直接读出
    free_col = next(c for c in range(n) if c not in pivot_cols)
    x = [Fraction(0)] * n
    x[free_col] = Fraction(1)
    for i, c in enumerate(pivot_cols):
        x[c] = -M[i][free_col]
    return x


def _to_integers(xs: list[Fraction]) -> list[int]:
    """
    把一组正分数按比例缩放为最小正整数。

    步骤：
      1. 取所有分母的最小公倍数，把分数全部化为整数；
      2. 再除以这些整数的最大公约数，得到最简整数比。
    """
    lcm = reduce(lambda a, b: a * b // gcd(a, b), (x.denominator for x in xs), 1)
    ints = [x * lcm for x in xs]                     # 此时均为整数
    common = reduce(gcd, (abs(x.numerator) for x in ints))
    return [x.numerator // common for x in ints]


def _solve_coeffs(parsed: tuple[list, list]) -> list[int]:
    """
    求解配平系数并归一化为最小正整数。

    异常:
        BalanceError: 零度不为 1（欠定/矛盾），或解中出现异号（元素不守恒）
    """
    matrix = _build_matrix(parsed)

    x = _null_vector(matrix)
    if x is None:
        raise BalanceError(
            "该方程式无法满足元素守恒：可能存在多余的物质，"
            "或某个元素只出现在方程式的一侧"
        )

    # 解向量必须所有分量同号：全负则整体取反，异号则无法配平
    if all(v <= 0 for v in x):
        x = [-v for v in x]
    if any(v <= 0 for v in x):
        raise BalanceError(
            "该方程式无法配平：某些物质在任何守恒方案中系数都为 0，"
            "请检查反应物/生成物是否写错"
        )

    return _to_integers(x)


# ── 结果组装 ──────────────────────────────────────────────────


def _format_equation(reactants: list[str], products: list[str],
                     coeffs: list[int]) -> str:
    """把系数与物质文本组装成配平后的方程式字符串。"""
    n = len(reactants)
    left = _format_side(reactants, coeffs[:n])
    right = _format_side(products, coeffs[n:])
    return ' + '.join(left) + ' → ' + ' + '.join(right)


def _format_side(texts: list[str], coeffs: list[int]) -> list[str]:
    """格式化一侧：系数为 1 时省略，其余写成 'k 物质'。"""
    return [f'{c} {t}' if c != 1 else t for c, t in zip(coeffs, texts)]


# ── 简易 CLI 测试 ─────────────────────────────────────────────

if __name__ == '__main__':
    # 每条用例：方程式 → 期望输出；期望为 None 表示应当报"无法配平"
    test_cases = [
        ("Fe + O2 → Fe2O3",
         "4 Fe + 3 O2 → 2 Fe2O3"),
        ("C2H6 + O2 → CO2 + H2O",
         "2 C2H6 + 7 O2 → 4 CO2 + 6 H2O"),
        ("KMnO4 + HCl → KCl + MnCl2 + Cl2 + H2O",
         "2 KMnO4 + 16 HCl → 2 KCl + 2 MnCl2 + 5 Cl2 + 8 H2O"),
        ("H2 + O2 → H2O",
         "2 H2 + O2 → 2 H2O"),
        ("N2 + H2 → NH3",
         "N2 + 3 H2 → 2 NH3"),
        ("C3H8 + O2 → CO2 + H2O",
         "C3H8 + 5 O2 → 3 CO2 + 4 H2O"),
        ("CaCO3(s) → CaO(s) + CO2(g)",
         "CaCO3(s) → CaO(s) + CO2(g)"),
        ("C2H5OH + O2 → CO2 + H2O",
         "C2H5OH + 3 O2 → 2 CO2 + 3 H2O"),
        ("Fe2O3 + CO → Fe + CO2",
         "Fe2O3 + 3 CO → 2 Fe + 3 CO2"),
        ("Cu + HNO3 → Cu(NO3)2 + NO + H2O",
         "3 Cu + 8 HNO3 → 3 Cu(NO3)2 + 2 NO + 4 H2O"),
        # 无法配平：H 只出现在生成物一侧，任何方案中 Fe2O3 系数都得为 0
        ("Fe + O2 → Fe2O3 + H2O",
         None),
    ]

    all_ok = True
    for eq, expected in test_cases:
        try:
            result = balance_equation(eq)
            if expected is None:
                all_ok = False
                print(f" [X]  {eq}  ->  {result}  (期望: 无法配平)")
            else:
                ok = result == expected
                all_ok &= ok
                print(f" [{'√' if ok else 'X'}]  {eq}  ->  {result}")
                if not ok:
                    print(f"      期望: {expected}")
        except BalanceError as e:
            if expected is None:
                print(f" [√]  {eq}  ->  无法配平 ({e})")
            else:
                all_ok = False
                print(f" [X]  {eq}  ->  异常: {e}")

    print()
    print('=' * 40)
    print('全部通过!' if all_ok else '有失败用例！')
