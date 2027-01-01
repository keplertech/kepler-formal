<!--
Copyright 2026 keplertech.io
SPDX-License-Identifier: Apache-2.0
-->

# Multi-cycle swap

A four-cycle step that saves a word in the upper half of a memory and reads a
word of the lower half. `mode_swapped_order.v` trades the two accesses when the
mode bit of the step is set. While the reset is held off, the outputs are equal
to those of `fixed_order.v` in every cycle, and the memory and one register
differ inside the step.

SEC leaves the reset free, and reports the pair as different. A reset in the
middle of a step cancels the memory write of one design, when the other one has
already written. A later read of that word gives different outputs.

`mode_swapped_order_bug.v` saves a wrong value to word 0. It is reported as
different as well, so the result alone does not show this error.
