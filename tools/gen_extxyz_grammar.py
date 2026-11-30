#!/usr/bin/env python3
"""Run extxyz's grammar generator with its output going to a given directory.

usage: gen_extxyz_grammar.py <extxyz_kv_grammar.py> <output directory>

The generator (which needs the `pyleri` package) writes
extxyz_kv_grammar.c and extxyz_kv_grammar.h to the current directory.
"""
import os
import runpy
import sys

script, outdir = os.path.abspath(sys.argv[1]), sys.argv[2]
os.makedirs(outdir, exist_ok=True)
os.chdir(outdir)
sys.argv = [script]
runpy.run_path(script, run_name='__main__')
