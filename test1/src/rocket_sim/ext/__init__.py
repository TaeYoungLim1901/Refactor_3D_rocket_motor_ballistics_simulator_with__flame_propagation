"""Extension analyses and corrections (Phase 6).

The rule that keeps the goldens safe: an extension must be an exact no-op at
its default settings. characterize.py is pure analysis (no engine imports
it); twophase.py IS consumed by the engines at config intake, but returns
the propellant object UNCHANGED when psi = 0 and the rate factor is exactly
1.0 -- bit-identity by construction, pinned by the golden suites.
"""
