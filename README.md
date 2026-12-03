# Ulam sequences of positive upper density have a hidden frequency on average

Andrei Shostka, 3 December 2026. ORCID [0009-0005-3524-6136](https://orcid.org/0009-0005-3524-6136).

This repository is the dated public release of the note. The PDF is the text. The source and the figures in `src/` build it with `tectonic src/hidden_frequency.tex` (the build tested before release).

## Abstract

Steinerberger observed a hidden frequency in the Ulam sequence $U(1,2)$: at one real $\alpha$, $\cos(\alpha a_n)<0$ for all but four of its first $10^7$ terms. We prove that such a frequency is forced, on average, in every Ulam sequence of positive upper density $d$: it has one fixed frequency $\theta\notin\mathbb{Z}$ such that, for every $t<d/(1-d)$, the mean of $\cos(2\pi a\theta)$ over its terms $a\le N$ is at most $-t$ for infinitely many $N$. We do not know whether $U(1,2)$ has positive upper density, nor do we show that $\theta$ is the frequency observed. The proof uses one consequence of Ulam's rule: all but finitely many terms have at most one representation as a sum of two distinct terms. It therefore applies to every set of positive integers of positive upper density in which all but finitely many elements have at most $s$ such representations. Such a set's overlaps with its shifts by its own elements have a finite sum, and this forces the measure on the circle whose Fourier coefficients are its two-point correlations along suitable cutoffs to carry, in atoms off zero, at least the mass of its atom at zero; $\theta$ is one of these atoms. Element by element, finitely many of these atoms give a negative cosine to every element outside a set of density zero fixed by the measure, with finitely many exceptions, each the smaller summand of a positive share of the elements at those cutoffs. In general, the argument can say neither how many frequencies are needed nor that all large $N$ work: we construct sum-free sets on which no single frequency suffices, for every $K$ one on which no $K$ atoms suffice, and one on which 'infinitely many $N$' cannot become 'all large $N$'. On forty-eight Ulam sequences $U(a,b)$ with $a,b$ odd, coprime and $9\le a<b\le30$, computed up to $10^8$, every member except four has a negative cosine at one of two measured spectral lines of its sequence.

## Files and their SHA-256

| file | sha256 |
|---|---|
| `hidden_frequency_note.pdf` | `f6857b3614d81557a90f710a4179141170488a4dcabb3b0a6b72850805d4cdbb` |
| `src/hidden_frequency.tex` | `64f55b1fe5b6108143e332ec838b4864c8db4740a6526409437cd1f8802550c2` |
| `src/figs/fig_phase.pdf` | `e2e587d9d47961ba4f873b30a73bab4342c16bae9ff92c58d9ff61c269ff13fd` |
| `src/figs/fig_torus.pdf` | `a971a7a0c9ace13b5c0a49f64a022d71821cdd12996ca5c28a8d5baf3fd04e88` |
| `checks/claims_run.txt` | `737204c2a867ecd3dae8f651cf406b6990a9df9916efe26ce434e7e41a6041ab` |

`checks/claims_run.txt` is the output of the script that recomputes the note's printed numbers from their definitions and checks its quotations against their sources, run on this text before release. Its labels 'l.N' name lines of a working copy of the source, not of `src/hidden_frequency.tex`, and its section headings name internal review steps. Two of its checks need a stored data disk that was not attached on the release machine; they are reported as failed, with the reason, and a substitute check is reported beside them.

## Licence

No licence is granted: all rights are reserved by the author. You may read, download and cite the files.

## Use of AI tools

The note was produced with AI models under the author's direction; see its section 'Use of AI tools' (p. 17).
