# Scale-free moments of blackbody photons and temperature mixtures

[Manuscript](blackbody_moments.pdf) · [LaTeX source](blackbody_moments.tex) · [Numerical checks](check_moments.py)

This research note studies the energy $X$ of a photon drawn **by number** from an ideal, full-band blackbody spectrum. Write $m_j=\mathbb E[X^j]$. A common positive energy calibration cancels from the ratio

$$
\frac{200}{441}\frac{m_5 m_1}{m_3^2}-1.
$$

It vanishes for one temperature. For a mixture of positive temperatures it equals the variance of $T^2$ divided by its squared mean, evaluated after weighting each component's photon fraction by $T$ and renormalizing. Equal photon fractions at temperatures $T$ and $2T$ give an excess of $2/9$. A frequency-dependent detector response can change this value.

## Results and assumptions

- The Planck integral and Euler's even zeta evaluations give every normalized odd moment as a rational multiple of a power of the normalized third moment.
- The completeness of these polynomial relations is conditional on the arithmetic input in [OpenAI's preprint on odd zeta values](https://github.com/openai/math/blob/main/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/paper.pdf). The note states that input explicitly.
- The mixture identity and recovery of a known finite number of distinct temperatures up to scale use only classical moment methods. Recovery assumes exact data.

## Reproduction

Run the following in an environment with Python 3.9 or later, mpmath and a TeX distribution containing the New TX packages.

```sh
python3 check_moments.py
latexmk -pdf -interaction=nonstopmode -halt-on-error blackbody_moments.tex
```

The script integrates the photon distribution through order 11, computes coefficients with rational arithmetic, and checks a two-temperature example. It does not test algebraic independence.

This is an unsigned research note dated 17 December 2026. ChatGPT assisted with the derivations, drafting and numerical checks. The note has not been peer reviewed.
