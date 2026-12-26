"""
StoichKit 主程序入口 — 命令行化学计量工具

用法：
    python stoichkit.py balance "Fe + O2 → Fe2O3"   配平化学方程式
    python stoichkit.py interactive                  进入交互模式

交互模式中直接输入方程式即可配平，输入 exit / quit 或空行退出。
"""

import sys

from balancer import BalanceError, balance_equation


def cmd_balance(args: list[str]) -> int:
    """
    执行 balance 子命令：配平一条化学方程式。

    参数:
        args: 命令行参数列表，应恰好包含一个方程式字符串；
              若包含多个片段则自动用空格拼接（方便不经引号的输入）

    返回:
        进程退出码：0 成功，1 配平失败
    """
    if not args:
        print("错误: balance 子命令需要一个方程式参数", file=sys.stderr)
        print('示例: python stoichkit.py balance "Fe + O2 → Fe2O3"', file=sys.stderr)
        return 1

    equation = ' '.join(args)
    try:
        print(balance_equation(equation))
        return 0
    except BalanceError as e:
        print(f"无法配平: {e}", file=sys.stderr)
        return 1


def cmd_interactive(_args: list[str]) -> int:
    """
    交互模式：循环读取方程式并输出配平结果。

    输入 exit / quit 或直接回车即可退出。
    """
    print("StoichKit 方程式配平助手 — 交互模式")
    print('输入化学方程式（如 Fe + O2 → Fe2O3），exit / 回车退出\n')
    while True:
        try:
            line = input('balance> ').strip()
        except (EOFError, KeyboardInterrupt):
            print()
            break
        if not line or line.lower() in ('exit', 'quit'):
            break
        try:
            print('  ' + balance_equation(line))
        except BalanceError as e:
            print(f"  无法配平: {e}")
    print('再见！')
    return 0


def main(argv: list[str]) -> int:
    """根据子命令分发到对应的处理函数。"""
    if len(argv) < 2 or argv[1] in ('-h', '--help', 'help'):
        print(__doc__)
        return 0

    command, args = argv[1], argv[2:]
    if command == 'balance':
        return cmd_balance(args)
    if command == 'interactive':
        return cmd_interactive(args)

    print(f"未知命令: {command}", file=sys.stderr)
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == '__main__':
    sys.exit(main(sys.argv))
