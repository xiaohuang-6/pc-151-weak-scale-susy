# PC-151: Weak-Scale Spacetime Supersymmetry (Partial Result)

Certified analytical proofs, 80-dps Arb/mpmath calculations, zero-dependency ISO C++17 cross-check, 28-test adversarial tamper suite, and 2026 primary-source audit for Physics Commons problem **PC-151** (`PC-000151`): *Is weak-scale spacetime supersymmetry realized in nature?*

> **Scope:** Strictly a **partial result**. PC-151 asks whether weak-scale superpartners exist and what mediates SUSY breaking; resolving it requires new experimental measurements (`Answered by: Needs experiment`). No fabricated exclusion curves, no redistributed PDFs or `.tex` sources, and no claim of solving the open experimental question are made here.

## Repository Contents

- `proof.md` — Full derivation and tables for Theorems 1–5 and primary-source audit.
- `log.md` — Chronological research log, including caught & fixed bugs, deleted unrelated downloads, and scheme-consistency audit.
- `scripts/prove_theorem_1.py` — Exact anomaly cancellation (including Witten $SU(2)_L$), Yukawa holomorphy, $R$-parity / 48 RPV couplings, Coleman–Weinberg quadratic cancellation, and 80-dps Arb 1-loop gauge coupling unification (SM, MSSM, MSSM+$N_5$ messengers).
- `scripts/prove_theorem_2.py` — Neutralino/chargino matrix invariants, Schur-complement pure-higgsino $\mathcal{O}(1/M)$ ($\Delta m^0 = 2\Delta m^\pm$ at large $\tan\beta$) and pure-wino custodial $\mathcal{O}(1/\mu^2)=0$ / IMS Eq. (2) / $\mathcal{O}(1/\mu^3)$ proofs, 1-loop stop-mixing Higgs mass bound, and $\Delta_{\mathrm{EW}} \ge 2\mu^2/m_Z^2$.
- `scripts/prove_theorem_3.py` — Exact 1-loop radiative chargino–neutralino splitting (consistent on-shell wino & higgsino, compared with IMS 2-loop polynomial fit), exclusive $\pi^\pm/e^\pm\nu/\mu^\pm\nu$ decay widths (cross-checked to $3.17\times 10^{-17}$ vs IMS Eq. (20)), and exact ATLAS pixel/SCT disappearing-track survival optimality (`arXiv:2603.08315`).
- `scripts/prove_theorem_4.py` — Ferrara–Girardello–Palumbo (1979) supertrace sum rule (O'Raifeartaigh + MSSM $\operatorname{Tr}Y=0$), CMSSM/GMSB/AMSB gaugino fingerprints, GMSB $N_5$ invariant & gravitino NLSP decay, and minimal AMSB tachyonic slepton proof.
- `scripts/prove_theorem_5.py` — Inelastic $Z$-exchange DM kinematic threshold vs LZ 2024/2025 (`arXiv:2410.17036`) and compressed-higgsino rectangle logarithmic accounting with verbatim outer headline boxes (`arXiv:2604.25604`, `arXiv:2603.08315`).
- `scripts/crosscheck.cpp` — Standalone zero-dependency ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`) cross-check engine.
- `scripts/audit_literature.py` — Dynamic primary-source audit (12 numerical comparisons + 22 opened-source entries, zero hardcoded `verified`/`confirmed` booleans).
- `scripts/check_all.py` — Master verification suite (recompiles C++17 and asserts byte-identical JSON, checks all physics invariants, runs 28/28 adversarial tamper tests, enforces `PYC_COUNT=0`, verifies SHA-256 `manifest.json`).
- `scripts/build_manifest.py` — Deterministic SHA-256 manifest generator (`manifest.json`).
- `results/*.json` — Deterministic output datasets produced by the scripts above.
- `trace/events.jsonl` — Redacted research tool trajectory.
- `verify.sh` — Single-command reproducibility entry point (refuses `PYTHONOPTIMIZE=1` and `python3 -O`).

## Reproduce

```bash
./verify.sh
```

To verify full end-to-end recomputation determinism:

```bash
python3 -B scripts/check_all.py --recompute --skip-manifest
```

Requires Python 3.11+ with `sympy`, `python-flint`, `mpmath`, and `g++` with C++17 support.

## License

Code is licensed under **Apache-2.0**. Text, proofs, tables, and derived JSON datasets are licensed under **CC BY 4.0**. See `LICENSE`.
