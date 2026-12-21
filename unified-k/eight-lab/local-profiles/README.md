# Verified finite-seller results for buyer-offering with a reserve

- **LOCAL_PROFILES.md** and **verify_local_profiles.py**: explicit independent seller neighborhood where every buyer distribution has a welfare guarantee of at least 0.819612 under adverse ties. Run `python3 -B verify_local_profiles.py` with assertions enabled. Standard library only.
- **ALGEBRAIC_CANONICAL.md** and **verify_algebraic_canonical.py**: fixed normalized rational seller reduction, exact rational-enclosure checker and examples, including where one high type is insufficient. Run `python3 -B verify_algebraic_canonical.py` with SymPy and assertions enabled.
- **AUDIT.md**: independent proof checks, exact numerical scopes, and replay results.

These are local and fixed-seller results, not a proof of the global eight-cost guarantee.
