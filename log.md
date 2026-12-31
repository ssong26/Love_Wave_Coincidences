# Work log

Times in UTC. All steps were done by Claude Opus 5.6 (Claude Code) unless stated otherwise.

## 2026-12-31 before 03:30: Problem, earlier results, numerical search
- The author asked for a further open problem; this one was selected. The three accepted results on the problem page and the problem note were read.
- Three kinds of search (combinations of sensitivities; walks inside the set of pairs with five coincidences; Newton search from random profiles and four random wavenumbers) found at most five coincidences. Early runs reported six and seven zeros; recomputation with 80 digits showed that these were rounding errors.
- No idea for a proof for all pairs. The author chose to try the local version.

## 2026-12-31 before 05:30: Local version
- Structure found: second and third order Wronskians of the sensitivities without zeros, fourth order with at most two. Seen at all random profiles tested. No proof by hand.
- The author chose to prove it first in an explicit parameter region.
- Taylor-model program. Problems on the way: cancellation of exponentials at large wavenumbers (solved by taking the exponential factor out); double zeros of the fourth order Wronskian (solved by a test of the second derivative).
- Some small holes in the rounding bounds were closed before the final run. Full run: 1040 of 1040 parts verified, 45 minutes on four cores.
- Review by the same model in a separate session: no error in the theorems; seven missing reasons added.

## 2026-12-31 after 05:51: This paper
- The author chose to write the paper.
- First version examined by a new session of the same model that was not told its origin: 13 remarks, among them an inadmissible trial function in the proof of Lemma 2.2 and an incomplete argument for the root in the tail. Corrected.
- Corrected version examined by another new session: no error that affects the theorems, five small gaps, filled.
- The experiment on random profiles was run again with 1000 profiles, because the earlier program had recorded W(l,b,a) and not W(l,h,b), which the paper uses. Both show the pattern.

## 2026-12-31 after 06:50: Stress test and final run
- The author had the paper and the programs tested by Codex (GPT-6.3 Astra Light). No counterexample. Findings: m_1 written for lambda_1 in the brackets for W_3 in the tail (the program was right); the division routine gave a wrong error bound when an intermediate product overflowed, which needs numbers above 1e125; the log checker accepted repeated lines and wrong sign fields. All corrected.
- The changes were examined by a new session of Claude: no error that affects the theorems; the multiplication routine had a similar weakness for factors below about 1e-308. Corrected.
- Full run with the corrected program. Apart from the new fields in the logs, all 1040 logs agree with those of the first run.
