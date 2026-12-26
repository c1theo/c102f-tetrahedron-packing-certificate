#!/usr/bin/env python3
"""Strict AST, Hygiene, and Orthogonality Auditor for verify_c102f_v1.py and verify_c102f_v2.py."""
import ast
import os
import sys

ALLOWED_IMPORTS_V1 = {"json", "math", "sys", "fractions", "itertools"}
ALLOWED_IMPORTS_V2 = {"json", "math", "sys"}
FORBIDDEN_CALLS = {"float", "eval", "exec", "compile", "__import__", "complex"}
LOCAL_PATH_PREFIXES = ("file:///", "/home/", "/Users/", ":\\Users\\")


def audit_one(path, allowed_imports, label):
    raw = open(path, "rb").read()
    if b"\r" in raw:
        raise ValueError(f"{label}: contains CR bytes (must be LF-only)")
    text = raw.decode("utf-8")
    if "\u2014" in text:
        raise ValueError(f"{label}: contains em dash U+2014")
    if "\u2013" in text:
        raise ValueError(f"{label}: contains en dash U+2013")
    for tok in LOCAL_PATH_PREFIXES:
        if tok in text:
            raise ValueError(f"{label}: contains local filesystem path prefix {tok!r}")

    tree = ast.parse(text, filename=path)
    floats = 0
    divs = 0
    asserts = 0
    bad_calls = []
    imports = set()
    top_defs = set()

    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            top_defs.add(node.name)

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            floats += 1
        elif isinstance(node, ast.Div):
            divs += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                imports.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                imports.add(node.module.split(".")[0])
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in FORBIDDEN_CALLS:
                bad_calls.append(node.func.id)
            elif isinstance(node.func, ast.Attribute) and node.func.attr in FORBIDDEN_CALLS:
                bad_calls.append(node.func.attr)

    extra_imports = imports - allowed_imports
    if floats != 0 or divs != 0 or asserts != 0 or bad_calls or extra_imports:
        raise ValueError(
            f"{label} FAILED AST audit: floats={floats}, divs={divs}, asserts={asserts}, "
            f"bad_calls={bad_calls}, extra_imports={sorted(extra_imports)}"
        )
    print(f"  AST PASS [{label}]: imports={sorted(imports)}, floats=0, divs=0, asserts=0, "
          f"bad_calls=0, CR=0, em=0, en=0, leaks=0, top_defs={len(top_defs)}")
    return top_defs


def main():
    root = os.path.dirname(os.path.abspath(__file__))
    v1 = os.path.join(root, "verify_c102f_v1.py")
    v2 = os.path.join(root, "verify_c102f_v2.py")
    d1 = audit_one(v1, ALLOWED_IMPORTS_V1, "V1")
    d2 = audit_one(v2, ALLOWED_IMPORTS_V2, "V2")
    shared = (d1 & d2) - {"main"}
    if shared:
        raise ValueError(f"Orthogonality violation: shared top-level defs outside main: {sorted(shared)}")
    print(f"ORTHOGONALITY PASS: 0 shared top-level defs outside main (V1={len(d1)}, V2={len(d2)}, V2 has 0 fractions import)")


if __name__ == "__main__":
    main()
