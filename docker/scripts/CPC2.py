#!/usr/bin/env python3
"""CPC2 wrapper: keep the upstream -i/-o CLI, run the py3 API internally.

upstream: python2.7 CPC2-beta/bin/CPC2.py -i in.fa -o out.txt
wrapper : CPC2.py -i in.fa -o out.txt   (python3)
"""
import os
import sys
import warnings

warnings.filterwarnings("ignore", category=UserWarning)  # pkg_resources deprecation
sys.path.insert(0, "/opt/software")

# CPC2 resolves data/ and libs/ as relative paths internally, so the working
# directory must be switched to /opt/software. But the -i/-o values supplied by
# the caller are usually relative and would break after the switch, so resolve
# them to absolute paths first.
_OPTS_WITH_ARG = {"-i", "-o"}
_argv = sys.argv[1:]
_args_out = []
for _a in _argv:
    _args_out.append(_a)
    if _a in _OPTS_WITH_ARG and _argv.index(_a) + 1 < len(_argv):
        _v = _argv[_argv.index(_a) + 1]
        _args_out.append(os.path.abspath(_v))

os.chdir("/opt/software")
sys.argv = ["CPC2", *_args_out]

from CPC2 import main as cpc2_main  # noqa: E402

if __name__ == "__main__":
    cpc2_main()