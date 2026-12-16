# Comparison of Root-Finding Methods for Implied Volatility

This MATLAB project computes the implied volatility of a European call option under the Black-Scholes model using six numerical methods and compares their convergence behavior.

## Problem

Given a market price `C_mkt`, find the volatility `σ` that satisfies:

    f(σ) = C_BS(σ) − C_mkt = 0

This equation has no closed-form solution for `σ`, so numerical root-finding methods are required.

## Methods

| Method | Type | Initial Values |
|---|---|---|
| Bisection | Bracketing | `[0.01, 1.5]` |
| Regula Falsi | Bracketing | `[0.01, 1.5]` |
| Fixed-Point (`λ = 0.02`) | Open | `0.5` |
| Secant | Open | `0.5, 0.6` |
| Muller | Open | `0.5, 0.6, 0.7` |
| Newton-Raphson (derivative: vega) | Open | `0.5` |

Fixed-point iteration uses the relaxation form `g(σ) = σ − λ f(σ)`. All methods are implemented from scratch and require no additional MATLAB toolboxes.

## Scenarios

Common parameters: `S0 = 100`, `r = 0.05`, `T = 1`, true `σ = 0.25`, `tol = 1e-8`, and `max_iter = 400`.

| Scenario | Strike | Vega (approx.) |
|---|---|---|
| At-the-money (ATM) | `K = 100` | `37.8` |
| Deep out-of-the-money (OTM) | `K = 200` | `2.0` |

`C_mkt` is generated with the Black-Scholes formula using the known `σ = 0.25`, allowing the absolute error `|σ_k − σ_true|` to be tracked at every iteration.

## How to Run

Requires MATLAB R2016b or later. Open `implied_volatility.m` and click **Run**.

For each scenario, the script outputs a summary table (estimated `σ`, iteration count, final error) and a logarithmic error plot.

## Results

### Iteration Counts

| Method | ATM (`K = 100`) | Deep OTM (`K = 200`) |
|---|---|---|
| Bisection | 28 | 27 |
| Regula Falsi | 4 | 363 |
| Fixed-Point | 15 | 394 |
| Secant | 4 | 11 |
| Muller | 4 | 7 |
| Newton-Raphson | 4 | 8 |

### Convergence Plots

![ATM Convergence Plot](<img width="838" height="548" alt="image" src="https://github.com/user-attachments/assets/85f4abdb-5774-4309-9a93-9700cee8c33e" />
)
![Deep OTM Convergence Plot](<img width="837" height="532" alt="image" src="https://github.com/user-attachments/assets/555cd86f-cf55-4085-921a-63793f4a137d" />
)

### Observations

- In the ATM scenario, Regula Falsi, Secant, Muller, and Newton-Raphson all converge in 4 iterations.
- In the deep OTM scenario, vega becomes small. Regula Falsi slows down considerably because one endpoint stagnates, and Fixed-Point slows down because the fixed `λ` produces very short steps.
- Bisection requires a similar number of iterations in both scenarios, showing strong reliability regardless of curvature.
- Muller, Newton-Raphson, and Secant remain fast in both scenarios.

## Limitations

- Results depend on the initial values, the bracket, and `λ`; open methods are not guaranteed to converge for arbitrary guesses.
- Stopping criteria are not identical across all methods, so iteration counts serve as an approximate comparison.
- Error is measured against a known true `σ`, which is unavailable for real market data.
