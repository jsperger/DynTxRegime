# Living Specification: DynTxRegime R Package

## 1. Introduction and Scientific Purpose

This document provides a comprehensive technical specification of the `DynTxRegime` R package. Its purpose is to deconstruct the package's source code into its core algorithmic components, data structures, and mathematical foundations. This "living specification" will serve as the definitive source of truth for the existing implementation, ensuring that its scientific integrity is preserved during future development.

The `DynTxRegime` package is a research software tool designed to estimate optimal **Dynamic Treatment Regimes (DTRs)** from observational or clinical trial data. DTRs are a cornerstone of precision medicine, providing a sequence of decision rules that tailor treatment to an individual's evolving characteristics. The package implements several advanced statistical methods to achieve this, primarily falling into two categories:

1.  **Regression-Based Methods**: These methods, like the implemented **Q-Learning**, model the expected outcome (the "Q-function") under different treatment scenarios and find the optimal treatment by maximizing this function.
2.  **Weighting-Based Methods**: These methods, such as **Outcome Weighted Learning (OWL)**, reframe the problem as a weighted classification task. The goal is to find a decision rule that, if followed by the entire population, would lead to the best average outcome.

## 2. Package Structure and Dependencies

The `DynTxRegime` package follows a standard R package structure. The source code is highly organized, using an alphabetical file-naming convention that reflects the underlying class hierarchy and dependencies between modules.

### 2.1 Directory Structure

-   **`R/`**: Contains all R source code. The files are prefixed with letters (e.g., `A_`, `B_`, `C_`...) that appear to group related functionality. For example, files prefixed with `E_` contain the core Q-Learning and I-QLearn implementations, while files prefixed with `P_` through `S_` contain the various weighted learning methods (OWL, RWL, etc.).
-   **`man/`**: Contains documentation files for user-facing functions, conforming to the R documentation (Rd) format.
-   **`data/`**: Contains example datasets (e.g., `bmiData`) used in the package's documentation and examples.
-   **`DESCRIPTION`**: Provides metadata for the package, including its title, version, authors, and a full list of dependencies.
-   **`NAMESPACE`**: Declares the functions exported to the user and the functions imported from other packages, controlling the package's API.

### 2.2 External Dependencies

The package relies on several external R packages to perform its computations. The role of each key dependency is as follows:

-   **`methods`**: This is a base R package that is explicitly listed as a dependency because the `DynTxRegime` package is fundamentally built using the S4 object system for its data structures and methods.
-   **`modelObj`**: This is a critical dependency that provides a flexible, standardized interface for statistical modeling. It allows `DynTxRegime` to be agnostic to the specific regression solver. Users can specify a model via `buildModelObj()` and provide any compliant solver (e.g., `lm`, `glm`), which is then executed internally via the `modelObj::fit()` function.
-   **`stats`**: A base R package providing fundamental statistical functions. It is used for tasks such as formula manipulation (`as.formula`, `terms`) and accessing standard statistical models.
-   **`kernlab`**: Provides kernel-based machine learning algorithms. This dependency is essential for the weighted learning methods (like OWL), which use kernel functions (`linear`, `poly`, `radial`) to define the space of possible decision functions. It is also used for solving the quadratic programming problem that arises when using the hinge loss surrogate (`ipop` function).
-   **`rgenoud`**: Provides an advanced optimization function (`genoud`) that uses a genetic algorithm. This is likely used for optimizing the complex, non-convex, and potentially non-smooth objective functions that arise in the more advanced value-search methods.
-   **`dfoptim`**: Provides derivative-free optimization algorithms. This is used for optimizing objective functions where gradients are not available or are difficult to compute.

## 3. Data Structures and S4 Classes

The `DynTxRegime` package is built on a sophisticated hierarchy of S4 classes. These objects encapsulate data and behavior at different stages of the analysis, creating a robust and extensible system. The classes often follow a compositional pattern, where higher-level objects contain instances of lower-level ones.

### 3.1 Core Fitting and Modeling Classes

-   **`TypedFit`**: This is a fundamental, low-level class that acts as a container for a fitted model object. It inherits from `modelObjFit` (from the `modelObj` package) and adds a `type` slot (a character string) to identify the purpose of the regression (e.g., "Combined", "moMain", "Propensity").
    -   *Source*: `R/C_TypedFit.R`
    -   *Key Slots*: `fitObj` (the fitted model), `type`
-   **`OutcomeSimpleFit`**: This class inherits from `TypedFit` and `TxInfoNoSubsets`. It specifically represents the result of an outcome regression for a single decision point without complex subset rules. Its primary role is to hold the fitted Q-function model and provide methods for prediction (`.predictAll`).
    -   *Source*: `R/D_OutcomeSimpleFit.R`
-   **`OutcomeObj`**: Acts as a container for the result of an outcome modeling step. Its main purpose is to hold different types of outcome fit objects (e.g., `OutcomeSimpleFit`, `OutcomeIterateFit`) in its `@outcome` slot, providing a consistent interface.
    -   *Source*: `R/D_OutcomeObj.R`

### 3.2 Q-Learning Class Hierarchy

The `qLearn` function returns a nested structure of S4 objects that represents the complete analysis for a single stage.

1.  **`QLearn` (Top-Level Object)**: This is the main object returned to the user. It contains the step number of the Q-Learning algorithm and an `@analysis` slot.
    -   *Source*: `R/E_class_QLearn.R`
    -   *Key Slots*: `step`, `analysis`
2.  **`QLearnObj`**: This object is held in the `@analysis` slot of a `QLearn` object. It combines all the components of a single Q-learning step.
    -   *Source*: `R/E_class_QLearn.R`
    -   *Contains*: `OutcomeObj`, `TxObj`, `DynTxRegime`

### 3.3 Weighted Learning Class Hierarchy

The weighted learning methods (`owl`, `rwl`, etc.) use a similar but distinct hierarchy, built around a generalized learning framework.

-   **`Learning` / `LearningMulti`**: These classes are the core engines for all weighted learning methods. They contain the results from the propensity model fitting, the optimization routine, and the final estimated optimal regime.
    -   *Source*: `R/O_LearningObject.R`
    -   *Key Slots*: `propen` (a `PropensityObj`), `optim` (an `OptimObj`), `optimal` (an `OptimalObj`)
-   **`OWL` (Top-Level Object)**: This is the main object returned by the `owl` function. Like `QLearn`, it acts as the primary container for the entire analysis.
    -   *Source*: `R/P_class_OWL.R`
    -   *Key Slots*: `analysis` (contains a `Learning` or `LearningMulti` object)

### 3.4 Supporting Classes

-   **`TxObj` and variants (`TxInfo...`)**: A family of classes used to manage information about the treatment variable, including its name, the set of possible values (superset), and any rules defining feasible subsets for patients.
    -   *Source*: `R/B_TxObj.R`, `R/B_TxInfoBasic.R`, etc.
-   **`KernelObj`**: A container that holds the specification for a kernel function (e.g., type, parameters) used in methods like OWL. It standardizes the interface to the `kernlab` package.
    -   *Source*: `R/K_KernelObj.R`
-   **`Surrogate`**: A simple container holding the surrogate loss function to be used in the optimization step of weighted learning methods.
    -   *Source*: `R/L_Surrogate.R`
-   **`OptimalObj`**: A container for the results of the optimization step, holding the decision function, the recommended optimal treatment, and the estimated value of the regime.
    -   *Source*: `R/A_OptimalObj.R`

## 4. Core Algorithms and Mathematical Foundations

This is the most critical section of the document. It provides a detailed breakdown of the key algorithms implemented in the package, linking the source code to the underlying mathematical theory.

### 4.1 Q-Learning (Regression-Based)

**Summary:** Q-Learning is a regression-based method for estimating the optimal dynamic treatment regime. It operates via backward recursion, starting from the last treatment decision and moving backward in time. At each stage, it uses regression to estimate the "Q-function"—the expected outcome conditional on patient history and treatment—and determines the optimal action by maximizing this function.

**Source Code Traversal:**
The implementation is modular, with responsibilities separated across multiple files and S4 classes.
-   **Entry Point:** `R/E_qLearn.R` defines the user-facing `qLearn()` function.
-   **Class Definition:** `R/E_class_QLearn.R` defines the `QLearn` S4 class and its constructor, `.newQLearn()`, which dispatches based on the input `response` to handle the first vs. subsequent steps of the recursion. The core logic resides in the internal `.qLearn()` function.
-   **Outcome Modeling:** `R/D_OutcomeObj.R` defines the `.newOutcomeObj()` method, which orchestrates the fitting of the outcome model by calling `.newOutcomeFit()`.
-   **Model Formula Construction:** `R/D_newModel.R` contains `.newModel()`, which dynamically builds the Q-function's regression formula from the `moMain` and `moCont` objects.
-   **Regression Fitting:** `R/D_OutcomeSimpleFit.R` defines a method for `.newOutcomeFit()` that prepares the data and calls the generic fitter, `.newTypedFit()`.
-   **Core Solver Call:** `R/C_TypedFit.R` contains `.newTypedFit()`, which makes the crucial call to `modelObj::fit()` to perform the actual regression using the user-specified solver.

**Algorithmic Description:**
For a two-stage DTR, the algorithm proceeds as follows:

1.  **Stage 2 (Final Stage):**
    -   The `qLearn()` function is called with the final observed outcome ($Y$) as the `response`.
    -   It fits a regression model for the Q-function at stage 2: $Q_2(H_2, A_2) = E[Y | H_2, A_2]$. The user provides the model specification via `moMain` (for main effects of covariates $H_2$) and `moCont` (for treatment interaction effects).
    -   The function uses the fitted model to predict the expected outcome for every possible treatment option for each patient.
    -   The optimal treatment for each patient at stage 2, $d_2^*(H_2)$, is the one that maximizes the predicted Q-function.
    -   The estimated optimal value function at stage 2 is calculated: $V_2^*(H_2) = \max_{a_2} \hat{Q}_2(H_2, a_2)$.
    -   A `QLearn` object is returned containing all these results, including the estimated value function $V_2^*(H_2)$.

2.  **Stage 1 (First Stage):**
    -   The `qLearn()` function is called again, but this time the `response` argument is the `QLearn` object from the Stage 2 analysis.
    -   The method extracts the estimated optimal value function from the previous step, $\hat{V}_2^*(H_2)$, to use as the pseudo-outcome for the Stage 1 regression.
    -   It fits a regression model for the Q-function at stage 1: $Q_1(H_1, A_1) = E[\hat{V}_2^*(H_2) | H_1, A_1]$.
    -   As before, it finds the optimal treatment $d_1^*(H_1)$ and the estimated value function $V_1^*(H_1)$ by maximizing the fitted $\hat{Q}_1(H_1, A_1)$.

**Mathematical Formulation:**
At each stage $k$ (for $k = K, K-1, \dots, 1$), Q-Learning estimates the Q-function, $Q_k(H_k, A_k) = E[V_{k+1}^*(H_{k+1}) | H_k, A_k]$, where $V_{K+1}^* = Y$ (the final outcome). The package models this conditional expectation using a linear model (or a user-specified alternative via `modelObj`):

$Q_k(H_k, A_k; \psi_k) \approx g_k(H_k; \beta_k) + c_k(H_k, A_k; \gamma_k)$

Within the package, this is implemented by combining two model objects:
-   `moMain`: Specifies the main effects portion, $g_k(H_k; \beta_k)$.
-   `moCont`: Specifies the contrast (treatment-interaction) portion, $c_k(H_k, A_k; \gamma_k)$. For a binary treatment coded as $\{0,1\}$ or $\{-1,1\}$, this is typically modeled as $A_k \cdot c(H_k; \gamma_k)$.

The parameters $\psi_k = (\beta_k, \gamma_k)$ are estimated by minimizing the squared error between the pseudo-outcome and the model prediction. The optimization objective at stage $k$ is:

$\hat{\psi}_k = \arg\min_{\psi_k} \sum_{i=1}^n \left( \hat{V}_{k+1}^*(H_{i,k+1}) - \left( g_k(H_{i,k}; \beta_k) + c_k(H_{i,k}, A_{i,k}; \gamma_k) \right) \right)^2$

Once the parameters are estimated, the optimal decision rule and value function are found by maximization:

-   Decision Rule: $d_k^*(H_k) = \arg\max_{a_k} \hat{Q}_k(H_k, a_k; \hat{\psi}_k)$
-   Value Function: $V_k^*(H_k) = \max_{a_k} \hat{Q}_k(H_k, a_k; \hat{\psi}_k)$

### 4.2 Outcome Weighted Learning (OWL)

**Summary:** Outcome Weighted Learning (OWL) is a method for estimating an optimal single-stage treatment regime by reframing the problem as a weighted classification task. Each patient is assigned a weight based on their observed outcome and their propensity for receiving the treatment they received. The algorithm then seeks to find a decision rule (a classifier) that performs best on this weighted dataset. This approach directly maximizes the expected outcome without needing to model the outcome regression (Q-function).

**Source Code Traversal:**
OWL is implemented through a generalized "Learning" framework, which is also used by other weighted methods in the package.
-   **Entry Point:** `R/P_owl.R` defines the user-facing `owl()` function, which validates inputs and prepares the analysis.
-   **Class Definition:** `R/P_class_OWL.R` defines the top-level `OWL` S4 class and its constructor, `.newOWL()`, which is a wrapper around the generalized `.newLearning()` function. It passes `.createowl` as the specific objective function builder.
-   **Generalized Learning Engine:** `R/O_Learning.R` and `R/O_LearningObject.R` contain the `.newLearning()` function and the `Learning` class, which orchestrate the entire process: propensity fitting, cross-validation, and optimization.
-   **Propensity Score Modeling:** `R/F_PropensityFit.R` is used to fit the propensity score model (`moPropen`) specified by the user.
-   **OWL Objective Function:** `R/P_class_.owl.R` defines the `.createowl()` method, which creates the specific objective function and gradient for the OWL loss that will be minimized by the optimizer.
-   **Kernel and Surrogate Objects:** `R/K_Kernel.R` and `R/L_Surrogate.R` (and related files) define the objects that encapsulate the kernel and surrogate loss function choices.
-   **Optimization:** `R/M_OptimKernel.R` and `R/N_CVInfo.R` manage the optimization and cross-validation procedures, calling solvers from `kernlab` (`ipop`) or `stats` (`optim`).

**Algorithmic Description:**
The algorithm proceeds as follows for a single-stage decision:

1.  **Propensity Score Estimation:**
    -   The algorithm first fits a propensity score model, $\pi(A|H) = P(A=a|H)$, using the `moPropen` model object provided by the user. This yields an estimated propensity, $\hat{\pi}(A_i|H_i)$, for each patient $i$.
2.  **Weight Calculation:**
    -   For each patient $i$, a weight, $W_i$, is calculated. The weight is the patient's observed outcome (reward), $Y_i$, divided by the estimated propensity of receiving the treatment they actually received: $W_i = Y_i / \hat{\pi}(A_i|H_i)$.
3.  **Weighted Classification:**
    -   The algorithm seeks a decision function, $f(H)$, that solves a weighted classification problem. The treatments are treated as class labels (e.g., +1 and -1). The goal is to find a classifier $f(H)$ that assigns the "correct" label, where correctness is measured by a loss function that is weighted by $W_i$.
    -   The decision function $f(H)$ is chosen from a flexible class of functions, typically defined by a kernel (e.g., linear, polynomial, radial basis function).
4.  **Optimization and Tuning:**
    -   The core of the method is an optimization problem to find the parameters of the decision function $f(H)$ that minimize the total weighted, regularized, surrogate loss.
    -   If multiple tuning parameters (`lambdas` or `kparam`) are provided, the algorithm uses cross-validation (`cvFolds`) to select the optimal parameter values that lead to the highest estimated value of the treatment regime.

**Mathematical Formulation:**
The scientific goal of OWL is to find a decision rule, $d(H)$, that maximizes the expected value (mean outcome), $V(d) = E[Y]$. Under standard causal assumptions, this value can be expressed as:

$V(d) = E\left[\frac{Y \cdot I(A = d(H))}{\pi(A|H)}\right]$

where $I(\cdot)$ is the indicator function. For a binary treatment $A \in \{-1, 1\}$, the optimal decision rule is $d(H) = \text{sign}(f(H))$, and maximizing the value is equivalent to solving the following optimization problem over a function space $\mathcal{H}$ (e.g., a Reproducing Kernel Hilbert Space):

$\min_{f \in \mathcal{H}} \left( R(f) + \lambda \Omega(f) \right)$

where $\Omega(f)$ is a regularization term (e.g., $||f||_{\mathcal{H}}^2$) with tuning parameter $\lambda$, and $R(f)$ is the empirical risk. The risk is formulated as a weighted classification loss:

$R(f) = \frac{1}{n} \sum_{i=1}^n w_i L(A_i, f(H_i)) = \frac{1}{n} \sum_{i=1}^n \frac{Y_i}{\hat{\pi}(A_i|H_i)} L(A_i, f(H_i))$

-   $Y_i$ is the observed reward for patient $i$.
-   $\hat{\pi}(A_i|H_i)$ is the estimated propensity for the observed treatment $A_i$.
-   $L(A_i, f(H_i))$ is a **surrogate loss function** (e.g., hinge, logit, exponential) that stands in for the intractable 0-1 classification loss. For example, the hinge loss is $L(A, f(H)) = \max(0, 1 - A \cdot f(H))$.

## 5. Internal Helper Functions and API

The package's public API (`qLearn`, `owl`, etc.) is supported by a rich internal API composed of non-exported generic functions and methods. This design promotes code reuse and separates concerns. Below are the most significant internal functions.

### 5.1 Q-Learning Internal API

-   **`.newQLearn(response, ...)`**: A generic function that acts as the primary internal constructor for the `QLearn` class. It uses S4 dispatch on the `response` argument to differentiate between the first step of Q-Learning (where `response` is a numeric vector) and subsequent steps (where `response` is a `QLearn` object from a previous stage).
-   **`.qLearn(...)`**: This is the core workhorse function for a single Q-Learning step. It is called by `.newQLearn` and is responsible for creating the `TxObj` and `OutcomeObj`, predicting the Q-function for all treatments, and finding the optimal value function.
-   **`.newOutcomeObj(...)`**: A constructor that encapsulates the entire outcome modeling process. It calls the lower-level `.newOutcomeFit()` function to perform the actual regression and packages the result into an `OutcomeObj`.
-   **`.newOutcomeFit(...)`**: A generic function that dispatches to different methods based on the model complexity (e.g., `OutcomeSimpleFit`, `OutcomeIterateFit`). It is responsible for orchestrating the model formula creation and calling the regression solver.
-   **`.newModel(...)`**: A utility function that programmatically constructs the R model formula for the Q-function by combining the main effects (`moMain`) and contrast/interaction effects (`moCont`).
-   **`.newTypedFit(...)`**: The lowest-level fitting wrapper. This function takes a complete `modelObj` and the data and makes the final call to `modelObj::fit()` to execute the regression. It then wraps the result in a `TypedFit` object.

### 5.2 Weighted Learning Internal API

-   **`.newOWL(...)`**: The internal constructor for the `OWL` class. It is a simple wrapper that calls the generalized `.newLearning` engine, passing the specific objective function creation method (`.createowl`) as an argument.
-   **`.newLearning(...)`**: The centralized engine for all weighted learning methods (`OWL`, `RWL`, `BOWL`, `EARL`). This powerful function handles the entire workflow: fitting the propensity model, calculating weights, setting up cross-validation, and calling the optimizer to minimize the specified objective function.
-   **`.createowl(...)`**: This method creates and returns the specific objective function and gradient function for Outcome Weighted Learning. This function is passed to the optimizer (e.g., `stats::optim` or `kernlab::ipop`) by the `.newLearning` engine.
-   **`.newKernelObj(...)`**: A constructor that validates the user's kernel specification and packages it into a standardized `KernelObj` for use in the learning algorithms.
-   **`.newPropensityObj(...)`**: A constructor that manages the fitting of the propensity score model via a call to `.newTypedFit`.