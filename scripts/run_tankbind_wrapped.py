"""
Run PoseX's TankBind driver under a minimal torch._six shim.

Why this exists
---------------
torchdrug 0.1.2 is the version TankBind's checkpoint was built with, and it must be that
version: the bond one-hot width depends on it, and the checkpoint hard-expects 19.
torchdrug 0.1.2 predates torch 2.0 and refers to `torch._six`, which torch 2.0 removed.

The entire usage is one line, in torchdrug/patch.py:

    elif not isinstance(name, torch._six.string_classes):

`name` there is the name of a buffer being registered. In torch 1.12, `string_classes`
was `(str, bytes)`. So the shim below restores exactly that tuple and nothing else.

This is deliberately a different kind of fix from editing model features. It affects a
type check on a *string identifier*, so it cannot change any tensor, any weight, or any
numeric result -- the model either registers its buffers or raises. Contrast the earlier
19-vs-20 bond-feature mismatch, which was NOT patched around, because narrowing a feature
vector by guesswork would silently change what the network sees.

Alternative considered and rejected: downgrading to torch 1.12 as TankBind's README says.
That is cleaner in principle but requires recompiling torch_scatter and torch_cluster
against the older torch, for a change that provably cannot affect the numbers.
"""
import sys
import types
import collections.abc

import torch

if not hasattr(torch, "_six"):
    _six = types.ModuleType("torch._six")
    _six.string_classes = (str, bytes)     # exactly torch 1.12's definition
    _six.int_classes = (int,)
    _six.container_abcs = collections.abc
    sys.modules["torch._six"] = _six
    torch._six = _six

# hand off to PoseX's own driver, unmodified
RUNNER = "/home/claude/cataai/posex/scripts/run_tankbind/run_tankbind.py"
sys.argv[0] = RUNNER
with open(RUNNER) as fh:
    code = compile(fh.read(), RUNNER, "exec")
exec(code, {"__name__": "__main__", "__file__": RUNNER})
