# How much more phase information could a PPT probe carry?

**Partial result for [PC-91335](https://github.com/OpenRSI-Foundation/physics-commons/issues/10817).** Alice and Bob each hold a sensing qubit and an ancilla of dimension $d\ge2$. The state has positive partial transpose (PPT) across the two laboratories. The generator is the sum of the two Pauli $Z$ operators, with identity on the ancillas. Readout may be joint.

[Pál et al.](https://doi.org/10.1103/PhysRevResearch.3.023101) attain $B_d=16\sqrt d/(1+\sqrt d)$ and conjecture optimality. Let $M_d$ denote the supremum of the quantum Fisher information over all allowed probes. Our [proof](proof.md) gives

$$
0\le \limsup_{d\to\infty}d^{3/2}(M_d-B_d)\le 2 .
$$

The previous upper coefficient from [Yu's Theorem 2](https://github.com/OpenRSI-Foundation/physics-commons/issues/13538) was 4. We also obtain a strictly smaller upper bound in **every** dimension, including for probes with coherence between the even and odd qubit sectors. Take the smaller of the two bounds in equations (1) and (10), restoring the factor of 16 for the original normalization.

For example, the table shows upper bounds on $d^{3/2}(M_d-B_d)$, rounded to six places. The entries are illustrative, with the exact bounds given in the proof.

| Ancilla dimension | Previous | Equation (1) | Equation (10) |
|---:|---:|---:|---:|
| 2 | 0.919458 | 0.856176 | 1.593461 |
| 4 | 1.338583 | 1.223015 | 2.016461 |
| 100 | 3.136254 | 2.697382 | 2.695681 |
| 10,000 | 3.901507 | 3.286686 | 2.130395 |

A further result in Section 6 proves $F_Q\le B_d$ in an explicit region near saturation of the PPT coherence estimate. Set $c=\|\rho_{00,11}\|_1$ (trace norm), $q$ equal to the weight on $01,10$, $\nu=1-q-2c$ and $\delta=\sqrt d\,q-2c$. The sufficient condition is $4C_s\delta\le\nu$, where $C_s$ is given there. For general states the conjecture remains open. None of these bounds shows that any probe actually exceeds $B_d$.

## How to check

[Sections 2–3](proof.md) control the two spectra and give a variational test for the information loss. Section 4 proves the finite bound. Section 5 weights the entries of the test according to the even sector and proves the asymptotic result. Section 6 uses a different test in the same basis. The arguments allow singular states and complex matrices. Equal ancilla dimensions are essential to the pair of marginal estimates.

The argument is analytic. For numerical cross-checks, use Python 3.11 with assertions enabled. [bounds.py](bounds.py) uses the standard library. [controls.py](controls.py) also uses NumPy, tested with 2.4.6. Run from this directory.

~~~sh
python3.11 -IB bounds.py
python3.11 -IB controls.py
~~~

The first program evaluates both caps and the earlier formula in 100-digit decimal arithmetic. The second runs seven probe tests in each dimension from 2 to 5 and five additional dimension comparisons. It checks the partial transpose, evaluates the ordered-pair formula directly, and compares it with the loss and trial matrices on the factor space. It uses absolute tolerance $2\cdot10^{-9}$ and a numerical support cutoff of $10^{-12}$. The samples include Pál's Fourier family, PPT mixtures with cross-sector terms and a zero-odd-weight boundary case. They are consistency checks. There is no registered machine checker for this expert-review question.

## Provenance

[Work record](log.md) · [Selected technical events](trace/steps.json) · [License](LICENSE.md)

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex with parallel AI assistance selected this question, derived the results, wrote the materials and performed the checks. No independent human mathematical verification is claimed.
