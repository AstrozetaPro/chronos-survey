#!/bin/zsh
cd -- "${0:A:h}" || exit 1
work/env/bin/python -B outputs/Chronos-M/hsc_access.py "$@"
read -k 1 "?Press any key to close"
