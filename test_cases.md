# Test Cases for DynTxRegime Specification

This document outlines a series of test cases designed to verify the correctness of the claims made in the `requirements_document.md`. These tests are conceptual and describe how one would programmatically confirm that the `DynTxRegime` package behaves as specified.

## 1. Q-Learning Algorithm Verification

### Test Case 1.1: Single-Stage Q-Learning Fit

*   **Objective:** To verify that a single-stage `qLearn` call correctly fits the specified Q-function model.
*   **Specification Claim:** `qLearn` uses `modelObj` to fit a regression model of the form `response ~ main_effects + treatment * interaction_effects`.
*   **Setup:**
    1.  Create a simple `data.frame` with known properties, containing covariates `H1`, `H2`, a binary treatment `A` (coded as 0/1), and an outcome `Y`.
    2.  Define `moMain <- buildModelObj(model = ~ H1, solver.method = 'lm')`.
    3.  Define `moCont <- buildModelObj(model = ~ H2, solver.method = 'lm')`.
*   **Execution:**
    1.  Run `fit_q <- qLearn(moMain = moMain, moCont = moCont, data = df, response = Y, txName = 'A')`.
    2.  Manually run `fit_manual <- lm(Y ~ H1 + A + A:H2, data = df)`.
*   **Verification:**
    1.  Confirm that `coef(fit_q)` produces coefficients that are numerically identical to `coef(fit_manual)`.
    2.  Use `optTx(fit_q, newdata = df)` and manually verify that the returned optimal treatment for a few sample rows is correct based on the signs of the interaction coefficients.

### Test Case 1.2: Two-Stage Q-Learning Pseudo-Outcome

*   **Objective:** To verify that a second-stage `qLearn` call correctly uses the estimated value function from the first stage as its pseudo-outcome.
*   **Specification Claim:** For a stage `k` analysis, the response variable is `V_{k+1}^*(H_{k+1}) = max_{a_{k+1}} Q_{k+1}(H_{k+1}, a_{k+1})`.
*   **Setup:**
    1.  Using the setup from Test Case 1.1, run the stage-2 analysis: `fit_stage2 <- qLearn(...)`.
    2.  Extract the estimated value function: `pseudo_outcome <- fit_stage2@analysis@optimal@estimatedValue`.
*   **Execution:**
    1.  Run the stage-1 analysis, passing the stage-2 object: `fit_stage1 <- qLearn(..., response = fit_stage2, ...)`.
    2.  Manually run a regression using the extracted pseudo-outcome: `fit_manual_s1 <- lm(pseudo_outcome ~ H1_s1 + A_s1 + A_s1:H2_s1, data = df_s1)`.
*   **Verification:**
    1.  Confirm that the coefficients from `coef(fit_stage1)` are numerically identical to `coef(fit_manual_s1)`. This directly validates the backward-recursion mechanism.

## 2. Outcome Weighted Learning (OWL) Verification

### Test Case 2.1: Propensity Score and Weight Calculation

*   **Objective:** To verify that OWL correctly fits the propensity score model and uses it to calculate the weights.
*   **Specification Claim:** OWL's internal `Learning` engine fits the `moPropen` model and uses its predictions to form weights $W_i = Y_i / \hat{\pi}(A_i|H_i)$.
*   **Setup:**
    1.  Create a simple `data.frame` with covariates `H`, a binary treatment `A` (coded as 0/1), and a reward `Y`.
    2.  Define `moPropen <- buildModelObj(model = ~ H, solver.method = 'glm', solver.args = list(family='binomial'))`.
*   **Execution:**
    1.  Run `fit_owl <- owl(moPropen = moPropen, data = df, reward = Y, txName = 'A', regime = ~H)`.
    2.  Manually fit the propensity model: `fit_propen_manual <- glm(A ~ H, data = df, family = 'binomial')`.
    3.  Manually get predictions: `pi_hat <- predict(fit_propen_manual, type = 'response')`.
    4.  Manually create the propensity for the *observed* treatment: `pi_obs <- ifelse(df$A == 1, pi_hat, 1 - pi_hat)`.
*   **Verification:**
    1.  Confirm that `coef(propen(fit_owl))` is identical to `coef(fit_propen_manual)`.
    2.  The internal weights used by the optimizer should be proportional to `Y / pi_obs`. This is harder to inspect directly but confirms the conceptual understanding.

### Test Case 2.2: Kernel-Based Decision Function

*   **Objective:** To verify that the `regimeCoef` from an OWL fit correctly define a decision boundary.
*   **Specification Claim:** OWL finds a decision function $f(H)$ (represented by `regimeCoef`) such that the optimal treatment is `sign(f(H))`.
*   **Setup:**
    1.  Use the `fit_owl` object from Test Case 2.1, with a linear kernel.
*   **Execution:**
    1.  Get the estimated optimal treatment: `opt_tx_pred <- optTx(fit_owl, newdata = df)`.
    2.  Get the regime coefficients: `betas <- regimeCoef(fit_owl)`.
    3.  Manually calculate the decision function for the data: `f_h <- as.matrix(df[all.vars(regime)]) %*% betas[-1] + betas[1]`.
    4.  Manually determine the optimal treatment: `opt_tx_manual <- ifelse(f_h > 0, 1, -1)` (assuming A is coded as +/- 1 for the decision function).
*   **Verification:**
    1.  Confirm that `opt_tx_pred` is identical to `opt_tx_manual` after aligning treatment codings. This validates the link between the regime coefficients and the final treatment recommendation.