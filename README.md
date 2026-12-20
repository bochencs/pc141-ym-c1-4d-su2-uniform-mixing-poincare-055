# Uniform mixing and Wilson area bounds in SU(2) lattice gauge theory

Local research manuscript dated 20 December 2026. Open mixing.pdf for the 20-page paper. The file mixing.tex is standalone and can be typeset with two runs of pdflatex. Its bibliography is inline.

## Reproduce the finite checks

Run the commands below inside this directory with Python 3.10 or later. The programs use only the standard library. Keep assertions enabled. Results are recorded in the logs directory. Exact inequalities use integers or rational numbers. Displayed decimals can differ in the last digit across Python versions.

    python3 -B strong.py
    python3 -B pin55.py
    python3 -B area.py
    python3 -B area_ext.py
    python3 -B area_periodic.py

* Sections 1–6 and Appendix A give the main single-plaquette argument. The file strong.py imports interval primitives and series terms from tilt.py. Running tilt.py directly is unnecessary and exercises an earlier half-coupling estimate.
* Appendix B covers arbitrary link pinning, spatial mixing and uniqueness. The script pin55.py checks the additional constants.
* Appendix C is independent of the mixing argument. The programs area.py, area_ext.py and area_periodic.py check the examples in C.1, C.5 and C.6 respectively. The bounds concern free or periodic boxes and infinite Gibbs states as specified. Arbitrary link pinning is used only for the mixing results.

These checks verify the finite estimates used in the accompanying analytic proof. The result concerns fixed lattice spacing. It leaves the continuum mass gap open.

The SHA256SUMS file covers every other archive member.

## AI trajectory

- Chronological sanitized trace: [trace/session_trace.jsonl](trace/session_trace.jsonl) (187 UTC events across 4 sessions)
- Overview: [AI_TRAJECTORY.md](AI_TRAJECTORY.md)
