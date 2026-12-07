# A continuation of the positive sign-uncertainty lower bound

Kairui Feng (SII; Tongji University)

The candidate radius is $r=2752003/5000000$. Its square is exactly $7573520512009/25000000000000=0.30294082048036$. The increase over the [previous open lower bound](https://github.com/teorth/optimizationproblems/pull/576) is $16512009/25000000000000$.

The witness keeps all 1,130 Gaussian triples from Bassem Abi-Farah's [certificate](https://doi.org/10.5281/zenodo.24907379). It moves the cosine and point mass together to the new radius with weight $199/200$. The degree-40 polynomial is recomputed using a Nyström approximation to the Fredholm equation, then stored as exact rational coefficients.

Let $I=[-r,r]$, $O=\mathbb R\setminus I$, and $\phi=1-v_{\rm ac}+\psi$ on $I$, extended by zero. In the dual argument of [Tomar, version 6](https://doi.org/10.5281/zenodo.23716092), the signed function-distribution pair $v$ is Fourier-antisymmetric. The point mass contributes $d\,g(r)\geq0$ for any admissible continuous self-Fourier $g$. With $W=1-v_{\rm ac}+\widehat\phi$ outside $I$ and $\rho=\widehat\phi-\psi$ on $I$, the dual identity gives
$$
0\geq \int_I \rho g+\int_O Wg.
$$
Writing $K$ for the restricted cosine transform, $\lVert K\rVert\leq\kappa<1$ and the self-Fourier equation give $\lVert g\rVert_{L^1(I)}\leq 2r(1-\kappa)^{-1}\lVert g\rVert_{L^1(O)}$. Therefore $W\geq m$, $|\rho|\leq e$ and $m>2re/(1-\kappa)$ exclude nonzero $g$ of radius at most $r$. The targets are $m=10^{-5}$ and $e=10^{-8}$.

The proof replay uses outward-rounded Arb interval arithmetic and a partition of $[r,1000]$. The tail is checked by eight integrations by parts and a bound on the eighth derivative. The independent replay uses closed-form Gaussian Fourier integrals to check the residual and critical neighborhoods. Its separate integration-by-parts bound covers $[579,\infty)$.

The computation and text were prepared with OpenAI Codex.

## Reproduce the interval proof

The base certificate is [Abi-Farah's 0.5504 witness](https://doi.org/10.5281/zenodo.24907379). Its SHA-256 is `fb28ecc94d9696f772de2388073b618a20739a158fb0a7872d085f7b0cda03f3`. The unmodified interval checker is `checker/check_cert_pm.py` at [Tomar v6](https://github.com/tejasvi/sign-uncertainty-constant/tree/fc089b812283a19f805502127442672ce58dbea9) and has SHA-256 `9280f8a8a7c170dc4818cc3f9338fbf4dc2d263e4d060a41921b6f91d725845b`. Python-FLINT supplies Arb.

```sh
python3 certify_blocks.py /path/to/check_cert_pm.py continued.json receipts --global-proof --workers 8
python3 certify_blocks.py /path/to/check_cert_pm.py continued.json receipts --combine
```

The original intervals are [r,1], [1,2], through [999,1000]. The verifier assigns the compact range and tail independent checks to atomic JSON receipts. The optional `split_early.py` verifies any unfinished original block below 8 in 128 closed rational subintervals and retains every subinterval receipt.

`proof-receipts.tar.gz` contains the 1,000 block receipts and the 128 subintervals that completed block [1,2]. The final coverage check used 493,311 interval evaluations. Extract the archive and run the `--combine` command to recheck completeness and the assumption hashes.
