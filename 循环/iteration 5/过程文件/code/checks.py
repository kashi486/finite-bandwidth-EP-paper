"""Uniform pass/fail bookkeeping for the verification scripts.

Every script registers its checks with an explicit tolerance through a Checker. At the end,
Checker.finish() writes the outcome into the script's JSON report, prints a summary and exits with
status 1 if any check failed. A clean exit therefore means every registered check passed.
"""
import os
import sys


class Checker:
    def __init__(self, name):
        self.name = name
        self.records = []

    def true(self, label, cond):
        ok = bool(cond)
        self.records.append({"check": label, "passed": ok})
        return ok

    def close(self, label, value, target, tol):
        err = abs(complex(value) - complex(target))
        ok = bool(err <= tol)
        self.records.append({"check": label, "passed": ok, "value": _num(value), "target": _num(target),
                             "abs_err": float(err), "tol": float(tol)})
        return ok

    def below(self, label, value, tol):
        ok = bool(abs(complex(value)) <= tol)
        self.records.append({"check": label, "passed": ok, "value": _num(value), "tol": float(tol)})
        return ok

    @property
    def failed(self):
        return [r for r in self.records if not r["passed"]]

    def finish(self, report):
        report["checks"] = {"n_checks": len(self.records), "n_failed": len(self.failed),
                            "all_passed": not self.failed, "details": self.records}
        status = "PASS" if not self.failed else "FAIL"
        print(f"[{self.name}] {status}: {len(self.records) - len(self.failed)}/{len(self.records)} checks passed")
        for r in self.failed:
            print(f"  FAILED: {r}")
        return report

    def exit(self):
        if self.failed:
            sys.exit(1)


def _num(x):
    if isinstance(x, (bool, str)):
        return x
    z = complex(x)
    return float(z.real) if z.imag == 0 else [float(z.real), float(z.imag)]


def ensure_dirs(*paths):
    for p in paths:
        os.makedirs(p, exist_ok=True)
