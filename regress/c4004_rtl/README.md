<!--
Copyright 2026 keplertech.io
SPDX-License-Identifier: Apache-2.0
-->

# Intel 4004 clone RTL trials

SEC inputs of issue 317: four RTL trials of one 4-bit CPU core behind the same
wrapper `cpu_top`, each with its 32x4 SRAM model.

`rtl_01.v`, `rtl_02.v`, `rtl_03.v` and `rtl_04.v` are copies of `keplertech/cfg/rtl_0N.v`
from <https://github.com/xtofalex/TR-1um_C4004_Clone2Build> at commit
`e8e387e`, licensed under Apache-2.0.

| File | Against `rtl_01.v` |
| --- | --- |
| `rtl_02.v` | Equal once in a clock cycle. Keeps the program counter in registers beside the stack memory. |
| `rtl_03.v` | Equal once in a clock cycle. Reads the index register one cycle early and writes the stack one cycle late for register instructions, so the memories agree at instruction ends only. |
| `rtl_04.v` | Equal once in a clock cycle. |
| `rtl_02_bug.v` | Not equivalent. `rtl_02.v` with one line removed: the register copy stays valid after INC. |
| `rtl_03_bug.v` | Not equivalent. `rtl_03.v` with one line removed: the register copy stays valid after the early read. |

`rtl_01.v` drives the program counter from the memory, which is read when the clock
falls, so the bus shows the old value while the clock is high. The others drive it
from registers, which change when the clock rises. Compared in every step the
pairs are different, so the cases here use `sec_compare_at_rising_edge: clk`. SEC
then proves 4 of the 12 outputs of the equal pairs, and reports the others as not
proved: no reset reaches the memory. It finds the error of `rtl_03_bug.v`. It does
not find the one of `rtl_02_bug.v` within the default limit of the search.

The reset `rst` is held for three cycles. The memory clock is
`~clk & rst_n & sram_ce_en`, so the memory must hold during reset.

The `rtl_01_vs_03_bug_step8.yaml` case also writes
`regress-output/c4004_rtl_01_vs_03_bug_step8.cex.json` when a difference is
found. Its candidate `items` can be passed to naja-schematic's `--diagnosis`;
see [counterexample reports](../../docs/cex-report.md) for replay and ID checks.
