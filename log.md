# Research & Verification Log — PC-151

Chronological summary of literature retrieval, derivations, caught & fixed bugs, and verification passes (matching the redacted tool trajectory in `trace/events.jsonl`).

## 1. Problem Retrieval & Duplicate Check

- Read `PC-151` (`PC-000151`, *Is weak-scale spacetime supersymmetry realized in nature?*) metadata and live problem page (`Last checked 2026-11-29`, `Answered by: Needs experiment`).
- Verified zero exact collisions on `OpenRSI-Foundation/physics-commons` via `GET search/issues` (`per_page=100`):
  - `"PC-151"`: 5 false-positive substring hits (`PC-10097`, `PC-591`, `PC-3575`, `PC-1990`, `PC-4354`), 0 exact matches.
  - `"weak-scale spacetime supersymmetry"`: 0 hits.
  - `"PC-000151"`: 0 hits.

## 2. Primary-Source Audit & Deleted Unrelated Hits

- Opened all 3 listed PC-151 sources (`hep-ph/9709356v1`, Wikipedia *List of unsolved problems in physics*, `arXiv:2601.06358`) plus 18 additional primary papers / PDG 2026 reviews (PDG 2026 Ch. 87 `2401.03827v4`, PDG 2026 Ch. 88 `rpp2026-rev-susy-2-experiment.pdf`, PDG 2026 Physical Constants `rpp2026-rev-phys-constants.pdf`, `2604.25604v2`, `2511.20042v2`, `2603.08315v2`, `2507.00296v2`, `2609.37215`, `2601.19695`, `2603.16191`, `2309.16823v2`, `2603.15007v2`, `1212.5989v3`, `2410.17036v3`, `1110.6926`, `1212.2655v2`, `hep-ph/9804359`, `hep-ph/0512090v4`, `hep-ph/9904378v2`) and 5 Crossref-verified classic DOIs (`1979`, `1981`, `1988`, `1998`, `1999`).
- **Deleted unrelated search hits prior to extraction:** `arXiv:1205.5811` (actually $B_s \to \mu^+\mu^-$ complementarity, not natural SUSY) and `arXiv:1306.4945` (unchecked search result) were deleted from scratch before PDF extraction and are not cited.
- **Problem-card freshness finding:** `arXiv:2603.15007v2` (ATLAS variable-RPV reinterpretation, CERN-EP-2026-054) was revised on **7 Dec 2026**, eight days after PC-151's `Last checked 2026-11-29` date.
- Zero PDFs or `.tex` sources are included in this public repository.

## 3. Caught & Fixed Bugs / Physics Corrections

1. **GitHub search repository slug (initial check):** First collision query mistakenly used `physics-commons/issues` (HTTP 422) instead of `OpenRSI-Foundation/physics-commons`; corrected immediately and verified after search rate-limit reset.
2. **PDG 2026 constants update:** Extracted `pdg2026_constants.txt` verbatim and updated `sin^2 theta_W(m_Z) (MSbar)` from `0.23129` to **`0.23122(6)`**, `m_W` from `80.3692` to **`80.3625(77) GeV`**, `m_Z` from `91.1880` to **`91.1879(20) GeV`**, and `G_F` from `1.1663788e-5` to **`1.1663785(6)e-5 GeV^-2`** across all scripts and C++17 verifier.
3. **1-loop wino radiative splitting scheme consistency (`T3` & `crosscheck.cpp`):** Initial draft mixed MSbar `c_W^2` with on-shell `m_W, m_Z`; switched primary calculation to consistent on-shell `c_W^2 = m_W^2/m_Z^2` matching Ibe–Matsumoto–Sato (`1212.5989`) Eq. (18), yielding asymptote `166.95 MeV` (0.57% vs MDM `166 MeV`, and `-2.48 MeV` at 1 TeV vs IMS 2-loop `164.11 MeV`).
4. **ATLAS Run-2 pixel/SCT barrel radii (`T3`):** Replaced approximate `[33, 122.5] mm` draft interval with the exact `arXiv:2603.08315` detector geometry: pixel layers at `33.25, 50.5, 88.5, 122.5 mm` and SCT layer 0 at `299 mm`, yielding exact 3-layer `[88.5, 122.5] mm` and 4-layer `[122.5, 299] mm` survival intervals.
5. **Theorem 1 (`prove_theorem_1.py`):**
   - Fixed SymPy assumption mismatch in `sp.sympify("4*N_g + 2")` by passing `locals={"N_g": Ng}`.
   - Fixed `python-flint 0.9.0` API call `.add_error(...)` -> `arb(mid, rad)`.
6. **Theorem 2 (`prove_theorem_2.py`):**
   - Fixed `mpmath` string conversion from `arb.mid()` to `M[i, j].mid().str(85, radius=False)`.
   - Replaced SymPy `.subs(sW**2 + cW**2, 1)` and `.subs(2*sb*cb, s2b)` with `.subs(sW**2, 1 - cW**2)` and `.subs(sb*cb, s2b/2)` so rational-coefficient cancellations match identically.
   - Kept `M_1` fixed during the pure-wino `1/mu` expansion (recovering IMS Eq. (2) verbatim via `.subs(mZ, mW/cW)`), and corrected the naive assertion `dm_wino_O2 != 0` to **`dm_wino_O2 == 0`** after SymPy proved exact custodial cancellation through $\mathcal{O}(1/\mu^2)$ in the pure-$W$ block (leading term enters at $\mathcal{O}(1/\mu^3) = m_W^4\sin 2\beta/\mu^3$, or $\mathcal{O}(1/\mu^2)$ via bino–wino mixing).
7. **Theorem 4 (`prove_theorem_4.py`):** Added `x_v: 0` (pseudo-modulus flat direction) and rational substitution prior to `MS2_block.eigenvals()` in the O'Raifeartaigh supertrace benchmark.
8. **Dynamic audit (`audit_literature.py`) & tamper suite (`check_all.py`):** Fixed key name `higgsino_asymp_MSbar_MeV` -> `higgsino_asymp_MeV` in both `audit_literature.py` and tamper test `T13_higgsino_asymp_wrong` (caught immediately when `T13` was not rejected on the first run!). Dynamic audit yields `checked=12, flagged=4, manual=22` with all 4 scale/scheme flags retained transparently (`A03`, `A06`, `A07`, `A08`).

## 4. Verification Summary

- All heavy execution, PDF extraction, compilation, double-run determinism checks, and remote clean-clone verification ran on compute nodes (never login nodes).
- Recompiled ISO C++17 cross-check (`-std=c++17 -O2 -Wall -Wextra -Werror`) matches committed `results/crosscheck_results.json` byte-identically on every `./verify.sh` execution.
- `28/28` adversarial tamper tests rejected, `python3 -O` and `PYTHONOPTIMIZE=1` refused, `PYC_COUNT=0`, `LEAK_HITS=0`, SHA-256 `manifest.json` verified.
