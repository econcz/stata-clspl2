{smcl}
{* *! version 2.0.1  02dec2026}{...}
{viewerjumpto "Syntax" "clspl2##syntax"}{...}
{viewerjumpto "Description" "clspl2##description"}{...}
{viewerjumpto "Postestimation" "clspl2##postestimation"}{...}
{viewerjumpto "Remarks" "clspl2##remarks"}{...}
{viewerjumpto "Examples" "clspl2##examples"}{...}
{viewerjumpto "Stored results" "clspl2##results"}{...}
{viewerjumpto "Warnings and troubleshooting" "clspl2##warnings"}{...}
{viewerjumpto "Limitations" "clspl2##limitations"}{...}
{viewerjumpto "What's new" "clspl2##whatsnew"}{...}

{title:Title}
{phang}
{cmd:clspl2} {hline 2} Convex Least Squares Programming (CLSP), a two-step estimator for underdetermined,
ill-posed or structurally constrained least-squares problems, based on the L2 norm
(i.e. the special case {it:α} = 1, in Mata)

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:clspl2}
{help strings:{it:string}}
{ifin}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{syntab:Problem definition}
{synopt :{it:string}}Problem type, a structural template for matrix
        construction. One of: {bf:ap}/{bf:tm} - allocation (tabular) matrix
        problem (AP), {bf:cmls}/{bf:rp} - constrained-model least squares
        (regression) problem, or {bf:anything else} - general CLSP problem
        (user-defined {bf:constraints({help strings:{it:string}})} and/or
        {bf:model({help strings:{it:string}}}).{p_end}

{syntab:Right-hand side}
{synopt :{opth b:(strings:string)}}Right-hand side vector,
        {help varname:{it:varname}} or {it:name of an existing matrix}. Must
        have as many rows as the design matrix {bf:A} = [{bf:C}, {bf:S}\
        {bf:M}, {bf:Q}] in {bf:A}{bf:z} = {bf:b} (please note that for AP, it
        should start with row sums). Required.{p_end}

{syntab:Left-hand side}
{synopt :{opth c:onstraints(strings:string)}}Block {bf:C} of the design matrix
        {bf:A} = [{bf:C}, {bf:S}\ {bf:M}, {bf:Q}], {help varlist:{it:varlist}}
        or {it:name of an existing matrix}. If {bf:C} and/or {bf:M} are
        provided, the matrix {bf:A} is constructed accordingly (please note
        that for APs/TMs, {bf:C} is constructed automatically and known values
        are specified in {bf:M}).{p_end}
{synopt :{opth s:lackvars(strings:string)}}Block {bf:S} of the design matrix
        {bf:A} = [{bf:C}, {bf:S}\ {bf:M}, {bf:Q}], {help varlist:{it:varlist}}
        or {it:name of an existing matrix}.{p_end}
{synopt :{opth mod:el(strings:string)}}Block {bf:M} of the design matrix
        {bf:A} = [{bf:C}, {bf:S}\ {bf:M}, {bf:Q}], {help varlist:{it:varlist}}
        or {it:name of an existing matrix}. If {bf:C} and/or {bf:M} are
        provided, the matrix {bf:A} is constructed accordingly (please note
        that for APs/TMs, {bf:C} is constructed automatically and known values
        are specified in {bf:M}).{p_end}
{synopt :{opth m:(#)}}Number of rows    in the problem {bf:X} ∈ ℝᵐˣᵖ in
        APs/TMs.{p_end}
{synopt :{opth p:(#)}}Number of columns in the problem {bf:X} ∈ ℝᵐˣᵖ in
        APs/TMs.{p_end}
{synopt :{opth i:(#)}}Grouping size for row    sum constraints in
        APs/TMs.{p_end}
{synopt :{opth j:(#)}}Grouping size for column sum constraints in
        APs/TMs.{p_end}
{synopt :{opt zerod:iagonal}}Add soft model rows {it:x}ₖₖ = 0 for the diagonal of
        {bf:X} in APs/TMs (for exact zeros, use equal bounds, e.g. a
        {bf:lowerbound()} and {bf:upperbound()} of {bf:0} on the diagonal
        cells).{p_end}

{syntab:Prior information}
{synopt :{opth lower:bound(numlist)}}Lower bounds on {bf:x}. If a single value
        is given, it is applied to all variables; otherwise, one value per
        element of {bf:x} is expected (a variable, i.e. a column shared by
        {bf:C} and {bf:M}; in APs/TMs, a cell of {bf:X}, row by row). The
        bounds apply to {bf:x} only, not to the row sums or the slacks (see
        {bf:slacksign}). A missing value ({bf:.}) denotes an unbounded side.
        The bounds are enforced exactly in both steps (bounded-variable least
        squares in Step 1, constraints in Step 2) and require a diagonal
        (0/1) {bf:Z}.{p_end}
{synopt :{opth upper:bound(numlist)}}Upper bounds on {bf:x}, specified as in
        {bf:lowerbound()}.{p_end}
{synopt :{opt slacks:ign}}Require the slack variables of {bf:S} to be
        non-negative ({it:S}ᵢᵢ = +1 encodes ≤, {it:S}ᵢᵢ = -1 encodes ≥), so
        that an inequality row is free on its feasible side and a
        least-squares row on its infeasible side. The reverse-sign slacks of
        {bf:Q} are never constrained.{p_end}
{synopt :{opt scale}}Equilibrate the columns of {bf:A}{bf:Z} (unit L2 norms)
        and solve both steps in the scaled variables (minimum norm in the
        scaled variables). Requires a diagonal (0/1) {bf:Z}.{p_end}

{syntab:Estimation (first step)}
{synopt :{opth r:(#)}}Number of refinement iterations for the
        pseudoinverse-based estimator {bf:ẑ} (default {bf:1}).{p_end}
{synopt :{opth z:(name)}}A symmetric idempotent matrix (projector) defining
        the subspace for Bott-Duffin pseudoinversion. By default, the identity
        matrix is used, reducing the Bott-Duffin inverse to the Moore-Penrose
        case.{p_end}
{synopt :{opth rcond:(real)}}Relative cutoff on the singular values of
        {bf:A}{bf:Z}: the singular values {it:σ} ≤ {cmd:rcond()}·{it:σ}ₘₐₓ are set to zero in
        {bf:A}ₖ, which is used in Step 1, for the right-hand side {bf:w}* of
        Step 2, and in Step 2. If {bf:0}, the default cutoff
        √(max(rows, columns)·{it:ε}) is applied; if {bf:-1}, the cutoff equals
        {bf:tolerance({help real:{it:real}})}; a number in (0, 1)
        is the cutoff itself (default {bf:0}).{p_end}
{synopt :{opth tol:erance(real)}}Tolerance of the estimator: convergence of the
        NRMSE between refinement iterations, the bounded least squares of
        Step 1 (KKT conditions), and the verification of Step 2. If {bf:-1},
        the {it:square root of machine epsilon} is applied; otherwise, a
        number in (0, 1) (default {bf:-1}).{p_end}
{synopt :{opth iter:ationlimit(#)}}Maximum number of iterations allowed in the
        refinement loop and of active-set passes in the bounded Step 1. If
        {bf:0}, the default of {bf:50} is applied (default {bf:0}).{p_end}

{syntab:Estimation (second step)}
{synopt :{opt nofinal}}Suppress the second step, which refines {bf:ẑ} at
        {it:α} = 1: {bf:z}* is the point closest to the unbounded
        estimate {bf:ẑ}₀ = {bf:A}ₖ⁺{bf:b} (in the L2 norm) subject to
        {bf:A}ₖ{bf:z} = {bf:w}* = {bf:A}ₖ{bf:ẑ}, the bounds, and the
        slack signs, computed exactly in Mata (a closed form without bounds, a
        dual semismooth Newton method with them). The solution is verified
        (bounds, equality, objective); if the verification fails, {bf:z} =
        {bf:ẑ} is returned with a note.{p_end}

{syntab:Other}
{synopt :{opth condtol:erance(real)}}Singular-value cutoff for the custom
        condition number function. If set to a {bf:missing value}, the
        implementation uses an internal relative cutoff of {bf:1e-14}.{p_end}

{synoptline}
{p2colreset}{...}
{p 4 6 2}
{help varname} and {help varlist} in {bf:b({help strings:{it:string}})},
{bf:constraints({help strings:{it:string}})},
{bf:slackvars({help strings:{it:string}})}, and
{bf:model({help strings:{it:string}})} may not contain time-series operators
or factor variables and are filtered by {ifin} with missing values being
excluded by default; see {help tsvarlist} and {help fvvarlist}.{p_end}
{p 4 6 2}
{opt by}, {opt collect}, {opt fp}, {opt rolling}, {opt statsby}, and {cmd:xi}
are allowed; see {help prefix}.{p_end}
{marker weight}{...}
{p 4 6 2}
{cmd:weight}s are not allowed; see {help weight}.
{p_end}
{p 4 6 2}
See {ul:{bf:Postestimation}} for features available after estimation.{p_end}

{marker description}{...}
{title:Description}

{pstd}
{cmd:clspl2} implements the {bf:Convex Least Squares Programming (CLSP)} estimator (Bolotov 2025), a
two-step estimator for underdetermined, ill-posed or structurally constrained
least-squares problems,
in Mata and without a convex-programming solver. The first step computes a pseudoinverse-based
(bounded) least-squares estimate, and the optional second step selects, among all solutions with the
same fit, the one closest to the pseudoinverse estimate in the L2 norm, i.e. the special case
{it:α} = 1 of {helpb clsp}. The estimation follows the CLSP 5.0 methodology.

{pstd}
{bf:Canonical form.} A problem is written as one linear system

{p 8 8 2}
{bf:A}{bf:z} = {bf:b},{space 4}{bf:A} = [{bf:C}, {bf:S}, {bf:0} \ {bf:M},
{bf:0}, {bf:Q}],{space 4}{bf:z} = ({bf:x}ᵀ, {bf:y}ᵀ, {bf:y}ᵣᵀ)ᵀ,{p_end}

{pstd}
where {bf:x} ∈ ℝⁿ are the unknowns of interest (in AP problems, the cells of
{bf:X} ∈ ℝᵐˣᵖ stored row by row, {it:n} = {it:mp}); {bf:C} ({it:k} × {it:n}) are
the
constraint rows, such as known totals or linear restrictions on {bf:x}; {bf:S}
({it:k} × {it:s}) holds
the coefficients of the slack variables {bf:y} of the constraint rows ({it:S}ᵢᵢ
= +1 for a "≤" row and
{it:S}ᵢᵢ = −1 for a "≥" row); {bf:M} ({it:l} × {it:n}) are the model rows, such
as a regression design
matrix or the selection of known cells; and {bf:Q} ({it:l} × {it:l}) holds the coefficients of the
residual slacks {bf:y}ᵣ of the model rows (it has no columns unless {cmd:r()} > 1). The right-hand
side {bf:b} stacks the right-hand sides of the constraint rows and of the model rows. All rows of
{bf:A}, the constraint rows included, are fitted in the least-squares sense: in
an inconsistent system,
the fit of the constraint rows is traded off against that of the model rows. Only the bounds on
{bf:x} and the signs of the slacks are enforced exactly.

{pstd}
{bf:Step 1: pseudoinverse estimate.} Let {bf:A}ₖ = {bf:U}ₖ{bf:Σ}ₖ{bf:V}ₖᵀ denote {bf:A}{bf:Z} with
the singular values {it:σ} ≤ {it:c}·{it:σ}ₘₐₓ set to zero, where {bf:Z} is a symmetric idempotent
matrix (a projector; by default, {bf:Z} = {bf:I}) and {it:c} is the relative cutoff of {cmd:rcond()}
(by default, √(max(rows, columns)·{it:ε}) with the machine epsilon {it:ε}). The
unbounded estimate is

{p 8 8 2}
{bf:ẑ}₀ = {bf:A}ₖ⁺{bf:b},{p_end}

{pstd}
i.e. the minimum-norm least-squares solution of {bf:A}ₖ{bf:z} = {bf:b}, which is the Moore-Penrose
solution of {bf:A}{bf:z} = {bf:b} when {bf:Z} = {bf:I} and no singular value is discarded. For
{bf:Z} ≠ {bf:I}, it equals the Bott-Duffin solution ({bf:Z}{bf:A}ᵀ{bf:A}{bf:Z})⁺{bf:Z}{bf:A}ᵀ{bf:b}
(with the cutoff squared on its eigenvalues), which restricts the estimate to the range of {bf:Z}, but it is computed
without squaring the condition number of {bf:A}{bf:Z}. The cutoff applies to all steps, and a
discarded singular value is treated as an exact zero; the effective rank is stored in {cmd:e(rank)}.
With bounds on {bf:x} or signed slacks, Step 1 solves the bounded least-squares problem

{p 8 8 2}
{bf:ẑ} ∈ argmin ‖{bf:b} − {bf:A}ₖ{bf:z}‖₂{space 3}subject to{space 3}{bf:l} ≤ {bf:z} ≤ {bf:u}{p_end}

{pstd}
by bounded-variable least squares (the Lawson-Hanson active-set method in the bounded form of Stark
and Parker), whose iterates are always feasible, and verifies the result by the Karush-Kuhn-Tucker
(KKT) conditions (if the active-set method reaches {cmd:iterationlimit()}
passes, it is continued until it converges). The estimate {bf:ẑ} satisfies the
bounds exactly; without bounds,
{bf:ẑ} = {bf:ẑ}₀. If {cmd:r()} > 1, Step 1 is repeated with {bf:Q} = diag(−sign({bf:e})), where
{bf:e} are the residuals of the model rows, until the NRMSE changes by less
than {cmd:tolerance()}; the misfit of the model rows is thus moved into {bf:y}ᵣ, and the constraint
rows can be met exactly at the cost of a Ridge-type compromise in {bf:x}.

{pstd}
{bf:Step 2: L2 correction.} The fitted vector {bf:w}* = {bf:A}ₖ{bf:ẑ} is unique, and
{it:ρ} = ‖{bf:b} − {bf:w}*‖₂ ({cmd:e(rho)}) is the smallest residual norm within
the numerical range of
{bf:A} under the bounds. Unless {cmd:nofinal} is specified, Step 2 selects among all solutions that
attain this fit the one closest to the unbounded estimate {bf:ẑ}₀ in the L2 norm:

{p 8 8 2}
{bf:z}* = argmin ‖{bf:z} − {bf:ẑ}₀‖₂²{space 3}subject to{space 3}{bf:A}ₖ{bf:z} =
{bf:w}*, {bf:l} ≤ {bf:z} ≤ {bf:u},{p_end}

{pstd}
i.e. the special case {it:α} = 1 of {helpb clsp}. The solution is unique and,
for {bf:Z} = {bf:I}, it
is the minimum-norm (bounded) least-squares solution. Without active bounds or signed slacks, it is
computed in closed form; otherwise, the exact minimizer is computed by a dual
semismooth Newton method.
The solution is verified (bounds, the equality rows, and an objective not larger than that of
{bf:ẑ}); if the verification fails, {bf:z}* = {bf:ẑ} is returned with a note.

{pstd}
{bf:Problem types.} The argument {it:string} selects how {bf:A} is built:

{phang2}
1. {bf:General problems} (any other string): {bf:A} is assembled from the supplied blocks
{cmd:constraints()}, {cmd:slackvars()} and {cmd:model()}, at least one of {bf:C} and {bf:M}; missing
blocks are zero blocks of conformable size.{p_end}

{phang2}
2. {bf:Allocation problems} ({bf:ap}), or tabular matrix problems ({bf:tm}) for flow variables: the
unknowns are the cells of {bf:X} ∈ ℝᵐˣᵖ, mostly an underdetermined problem. The constraint rows of
the row and column sums are built from {cmd:m()}, {cmd:p()}, {cmd:i()} and {cmd:j()}; for
{it:i} = {it:j} = 1,{p_end}

{p 12 12 2}
{bf:C} = [{bf:I}ₘ ⊗ {bf:1}ₚᵀ \ {bf:1}ₘᵀ ⊗ {bf:I}ₚ],{p_end}

{p 8 8 2}
and grouped totals ({it:i}, {it:j} > 1) sum {it:i} consecutive rows or {it:j} consecutive columns of
{bf:X}. {bf:b} starts with these totals; a supplied {bf:C} is appended below
them, and {bf:M} holds the
model rows, e.g. the selection of known cells.{p_end}

{phang2}
3. {bf:Constrained-model least squares} ({bf:cmls}), or regression problems
({bf:rp}): (over)determined
problems with {bf:M} a design matrix, the dependent variable as its right-hand side, and {bf:C}
linear restrictions on the
coefficients, e.g. on the signs of differences or lags of the data. Both {bf:C} and {bf:M} are
required.{p_end}

{pstd}
{bf:Numerical stability.} The condition numbers {it:κ}(·) = {it:σ}ₘₐₓ/{it:σ}ₘᵢₙ
are computed over the
singular values {it:σ} > {cmd:condtolerance()}·{it:σ}ₘₐₓ, which keeps the
results reproducible across
platforms: {cmd:e(kappaC)} = {it:κ}([{bf:C}, {bf:S}, {bf:0}]) of the constraint rows of {bf:A},
{cmd:e(kappaB)} = {it:κ}({bf:B}) with {bf:B} = {bf:A}[{bf:C}, {bf:S}, {bf:0}]⁺, and
{cmd:e(kappaA)} = {it:κ}({bf:A}). The angular alignment of the {it:k} constraint rows {bf:c}ᵢ is
measured by the root mean square alignment

{p 8 8 2}
RMSA = √(2/({it:k}({it:k} − 1))·∑ cos²({bf:c}ᵢ, {bf:c}ⱼ)),{space 3}RMSAᵢ =
√(1/({it:k} − 1)·∑ cos²({bf:c}ᵢ, {bf:c}ⱼ)),{p_end}

{pstd}
where the first sum runs over all pairs {it:i} < {it:j} and the second over all
{it:j} ≠ {it:i}. RMSA
lies in [0, 1]: values close to 1 indicate near-collinear rows and potential ill-conditioning,
values close to 0 near-orthogonal rows. {cmd:estat corr} deletes each constraint row in turn, refits
the model, and reports the RMSAᵢ together with the changes of the condition
numbers, of the NRMSE and
of the norms of {bf:ẑ}, {bf:z} and {bf:x} (a correlogram of the constraint rows).

{pstd}
{bf:Goodness of fit.} The statistics remain defined for underdetermined
problems. The normalized root
mean square error is NRMSE = ‖{bf:b} − {bf:A}{bf:z}‖₂ / (√{it:N}·sd({bf:b})), where {it:N} is the
number of rows of {bf:A} and sd(·) is the population standard deviation; the partial NRMSE and the
partial R² use the residuals of the model rows only (R² = 1 − ‖{bf:e}‖₂²/TSS, where TSS is the total
sum of squares of their right-hand side).
{cmd:estat ttest} tests H₀: the mean of a sample of NRMSE values equals the
observed NRMSE, where the
sample is obtained by resampling the fitted residuals with replacement (bootstrap, the default; the
null mean is then close to the observed NRMSE by construction, so that the test
checks the resampling
variability rather than the fit) or by re-estimating the model with a right-hand side of pure noise
({cmd:simulate}; Monte Carlo). The p-values are descriptive: the denominator of {it:t} is the
Monte Carlo standard error of the sample mean, which shrinks with {bf:samplesize()}, so that a
larger sample makes any nonzero difference significant. The sensitivity bands {bf:z} ∓ |{bf:z}|·{it:κ}({bf:A})·‖{bf:b} −
{bf:A}{bf:z}‖₂/‖{bf:b}‖₂ (and the corresponding parts for {bf:x} and {bf:y}) are a heuristic,
condition-weighted measure of sensitivity derived from the perturbation bound of
the condition number;
they imply no statistical coverage.

{marker postestimation}{...}
{title:Postestimation}

{pstd}
For total RMSA and sensitivity of [{bf:C}, {bf:S}] to dropping one row:
{break}
{cmdab:. clspl2 estat corr}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{synopt :{opt reset:}}Force recomputation of all diagnostic values instead of
        replaying previously stored results.{p_end}
{synopt :{opth thresh:old(real)}}If positive, limits the output to constraints
        with {bf:e(rmsa_i)} ≥ {bf:threshold({help real:{it:real}})}.{p_end}
{synopt :{opt bar}}Display a vertical bar chart for {bf:e(rmsa_i)} or for the
        stored result named in {bf:matrix({help strings:{it:string}})}. If the
        stored result is a matrix, a panel of bar charts is produced, with the
        number of columns controlled by {bf:ncols({help #:{it:#}})}. Mutually
        exclusive with {bf:hbar}.{p_end}
{synopt :{opt hbar}}Display a horizontal bar chart for {bf:e(rmsa_i)} or for
        the stored result named in {bf:matrix({help strings:{it:string}})}. If
        the stored result is a matrix, a panel of horizontal bar charts is
        produced, with the number of columns controlled by
        {bf:ncols({help #:{it:#}})}. Mutually exclusive with {bf:bar}.{p_end}
{synopt :{opth mat:rix(string)}}Stored result in e() to graph
        (default {bf:rmsa_i}). Requires {bf:bar} or {bf:hbar}.{p_end}
{synopt :{opth ncol:s(#)}}Number of columns in the graph panel when plotting
        a matrix (default {bf:1}). Requires {bf:bar} or {bf:hbar}.{p_end}

{synoptline}
{p2colreset}{...}

{pstd}
For the bootstrap or Monte Carlo t-test for the mean of the NRMSE:
{break}
{cmdab:. clspl2 estat ttest}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{synopt :{opt reset:}}Force a new generation of the t-test sample instead of
        replaying previously stored results.{p_end}
{synopt :{opth sample:size(#)}}Size of the sample of NRMSE values under
        H₀ (default {bf:50}).{p_end}
{synopt :{opth seed:(#)}}Optional random seed to override the default
        (default {bf:123456789}).{p_end}
{synopt :{opth dist:ribution(string)}}Distribution for generating synthetic
        {bf:b} vectors. One of: {bf:normal}, {bf:uniform}, or {bf:laplace}
        (default {bf:normal}). Requires {bf:simulate}.{p_end}
{synopt :{opt part:ial}}Run the t-test on the partial NRMSE: during
        simulation, the entries in {bf:C} are preserved and the entries in
        {bf:M} are simulated.{p_end}
{synopt :{opt sim:ulate}}Perform a parametric Monte Carlo simulation by
        generating synthetic right-hand side vectors {bf:b}. Otherwise, execute
        a nonparametric bootstrap procedure on residuals without
        re-estimation.{p_end}
{synopt:{opth l:evel(#)}}Set confidence level (default {bf:95}){p_end}

{synoptline}
{p2colreset}{...}

{marker remarks}{...}
{title:Remarks}

{pstd}
{break}For Python users, there is a standalone Python implementation
{browse "https://pypi.org/project/pyclsp/"} with the same functionality.
{break}Likewise, for R users, there is an R equivalent
{browse "https://cran.r-project.org/web/packages/rclsp/"}.
{break}For a Python-based Stata alternative, which solves the second step for
any {it:α} ∈ [0, 1] and chooses {it:α} by cross-validation, consult
{helpb clsp}. For {it:α} = 1, both commands give the same results (up to
the solver accuracy of {helpb clsp}).

{pstd}
The Mata class {cmd:CLSPL2} is compiled into the library {cmd:lclspl2.mlib}
(Stata 15.1 or higher); to rebuild it from the source, run
{cmd:do mata_clspl2.mata}.

{pstd}
To ensure cross-platform reproducibility, all CLSP implementations use a
{bf:modified condition number function} based on singular values, with a
relative cutoff equal to {bf:condtolerance * the largest singular value}.

{pstd}
The same estimator is available in Python
({browse "https://pypi.org/project/pyclsp/":pyclsp}), R
({browse "https://cran.r-project.org/package=rclsp":rclsp}), Julia
({browse "https://github.com/econcz/CLSP.jl":CLSP.jl}, a port of rclsp) and
MATLAB ({browse "https://github.com/econcz/mclspl2":mclspl2}); their READMEs
contain the same examples with their output.

{marker examples}{...}
{title:Examples}

        * AP (TM), based on a symmetric input-output table, with 10% of
        * known values
        {cmd:. clear}
        {cmd:. local seed = 123456789}
        {cmd:. set   seed  `seed'}

        * sample (dataset)
        {cmd:. local m      = 20}
        {cmd:. local p      = 20}
        {cmd:. mata: X_true =   rnormal(`m', `p',  0,  1 )}
        {cmd:. mata: X_true =       abs( X_true + X_true') / 2.0}
        {cmd:. mata: st_matrix("X_true", X_true)}
        {cmd:. mata: idx    = runiformint(trunc(0.1 * (`m' * `p')), 1, 1, `m' * `p')}

        * model
        {cmd:. mata: M      = I(`m' * `p')[idx,.]}
        {cmd:. mata: st_matrix("M",      M)}
        {cmd:. mata: b_row  = quadrowsum(X_true) }
        {cmd:. mata: b_col  = quadcolsum(X_true)'}
        {cmd:. mata: b_val  =        vec(X_true)[idx,.]}
        {cmd:. mata: st_matrix("rhs",    b_row\b_col\b_val)}
        {cmd:. quiet clspl2 ap, b(rhs) model(M) m(`m') p(`p') lowerbound(0)}
        {cmd:. quiet estat corr,  bar}

        * results
        {cmd:. display "true X:"}
        {cmd:. matlist X_true}
        {cmd:. display "X_hat: "}
        {cmd:. matlist e(x)}
        {cmd:. mata: ss_res = sum((st_matrix("X_true")  - st_matrix("e(x)"))         :^2)}
        {cmd:. mata: ss_tot = sum((st_matrix("X_true") :- mean(st_matrix("X_true"))) :^2)}
        {cmd:. mata: st_numscalar("r2_user", 1 - ss_res/ss_tot)}
        {cmd:. di as res %-32s "R2_user_defined:" %5.4f r2_user}
        {cmd:. estat ttest, samplesize(30) seed(`seed') distribution(normal)}

        * CMLS (RP), based on known stationary points and curvature signs of
        * y = Dx + e, x to be estimated (x is labeled beta in regression
        * analysis); the curvature rows are inequalities (slacksign)
        {cmd:. clear}
        {cmd:. local seed = 123456789}
        {cmd:. set   seed  `seed'}

        * sample (dataset): a cubic trend f(t) = 2 - 3t + 4t^3 on an ordered grid
        {cmd:. local k      = 100}
        {cmd:. local c      = 3}
        {cmd:. set obs `k'}
        {cmd:. mata: t      = rangen(-1, 1, `k')}
        {cmd:. mata: D      = J(`k', 1, 1), t, t:^2, t:^3}
        {cmd:. mata: b_true = (2 \ -3 \ 0 \ 4)}
        {cmd:. mata: st_matrix("b_true",  b_true)}
        {cmd:. mata: t_s    = (-0.5 \ 0.5)}
        {cmd:. mata: y      = D * b_true + rnormal(`k', 1, 0, 0.5)}
        {cmd:. mata: st_addvar("double", (("D" :+ strofreal(1..4)), "y"))}
        {cmd:. mata:  st_store(1::`k', 1..5, (D, y))}

        * model: f(1) = c (a row of ones), the signs of f''(t_i) (S_ii = +1
        * encodes f''(t_i) <= 0 for t_i < 0, S_ii = -1 encodes f''(t_i) >= 0
        * for t_i > 0), and f'(t_s) = 0 at the known stationary points t_s
        {cmd:. mata: st_matrix("b", `c' \ J(`k', 1, 0) \ J(2, 1, 0) \ y)}
        {cmd:. mata: C_f2   = J(`k', 2, 0), J(`k', 1, 2), 6 :* t}
        {cmd:. mata: C_f1   = J(2, 1, 0), J(2, 1, 1), 2 :* t_s, 3 :* t_s:^2}
        {cmd:. mata: st_matrix("C", J(1, 4, 1) \ C_f2 \ C_f1)}
        {cmd:. mata: st_matrix("S", J(1, `k', 0) \ diag(-sign(t)) \ J(2, `k', 0))}
        {cmd:. quiet clspl2 cmls, b(b) c(C) s(S) mod(D*) r(1) slacksign}

        * results
        {cmd:. display "true beta (x_M):"}
        {cmd:. matlist b_true'}
        {cmd:. display "beta hat (x_M hat):"}
        {cmd:. matlist e(x)'}
        {cmd:. display "slacks fixed at 0 (violated curvature rows): " e(n_fixed)}
        {cmd:. estat ttest, samplesize(30) seed(`seed') distribution(normal) partial}

        * CMLS (RP) with an inequality restriction beta_1 + beta_2 <= 1
        * encoded in S (S_11 = +1): without slacksign, the row is absorbed by
        * the free slack e(y) < 0; with slacksign, it is free on its feasible
        * side and a least-squares row on its infeasible side
        {cmd:. clear}
        {cmd:. set seed 1}
        {cmd:. set obs 50}
        {cmd:. generate double D1 = 1}
        {cmd:. generate double D2 = rnormal()}
        {cmd:. generate double y  = 0.8*D1 + 0.6*D2 + 0.1*rnormal()}
        {cmd:. mkmat y, matrix(Y)}
        {cmd:. matrix b = (1 \ Y)}
        {cmd:. matrix C = (1, 1)}
        {cmd:. matrix S = (1)}
        {cmd:. quiet clspl2 cmls, b(b) c(C) s(S) mod(D1 D2)}
        {cmd:. matlist e(x)'}
        {cmd:. matlist e(y)'}
        {cmd:. quiet clspl2 cmls, b(b) c(C) s(S) mod(D1 D2) slacksign}
        {cmd:. matlist e(x)'}
        {cmd:. matlist e(y)'}
        {cmd:. estat ttest, samplesize(30) seed(1) simulate distribution(laplace) partial}

        * AP (TM) with inconsistent totals (row sums: 21, column sums: 22) and
        * x >= 0: Step 2 attains the smallest residual e(rho) = e(residual)
        * and selects the minimum-norm correction of the unbounded estimate
        {cmd:. clear}
        {cmd:. matrix b = (1, 10, 10, 1, 10, 11)'}
        {cmd:. quiet clspl2 ap, b(b) m(3) p(3) lowerbound(0)}
        {cmd:. display e(rho) "  " e(residual) "  " e(final_status) "  " e(solver)}
        {cmd:. matlist e(x)}

        * AP (TM) 3 x 3 with x >= 0: a zero diagonal as soft model rows
        * (zerodiagonal) vs. exact zeros via equal bounds on the diagonal cells
        * (a single lowerbound() value applies to all cells)
        {cmd:. matrix b = (10, 1, 1, 10, 1, 1)'}
        {cmd:. quiet clspl2 ap, b(b) m(3) p(3) lowerbound(0) zerodiagonal}
        {cmd:. matlist e(x)}
        {cmd:. quiet clspl2 ap, b(b) m(3) p(3) lowerbound(0) upperbound(0 . . . 0 . . . 0)}
        {cmd:. matlist e(x)}

        * AP (TM) 4 x 4 with grouped totals: sums of row pairs (i = 2) and of
        * column pairs (j = 2)
        {cmd:. matrix b = (10, 20, 12, 20)'}
        {cmd:. quiet clspl2 ap, b(b) m(4) p(4) i(2) j(2)}
        {cmd:. matlist e(x)}

        * Linear regression with the 4th coefficient excluded by a diagonal
        * Z (a general problem without C rows): the other coefficients equal
        * OLS without the 4th regressor
        {cmd:. clear}
        {cmd:. set seed 3}
        {cmd:. set obs 30}
        {cmd:. mata: st_addvar("double", "D" :+ strofreal(1..4))}
        {cmd:. mata: st_store(., ., (J(30, 1, 1), rnormal(30, 3, 0, 1)))}
        {cmd:. generate double y = D1 + 0.5*D2 - 0.5*D3 + 0.2*rnormal()}
        {cmd:. mkmat y, matrix(b)}
        {cmd:. matrix Z = diag((1, 1, 1, 0))}
        {cmd:. quiet clspl2 general, b(b) mod(D*) z(Z)}
        {cmd:. matlist e(x)'}
        {cmd:. display e(rank)}
        {cmd:. regress y D2 D3}

        * General problem: the constraint row x_1 + x_2 = 1 conflicts with the
        * model rows x_1 = 1 and x_2 = 2; with r() > 1, the residual slacks Q
        * absorb the misfit of the model rows, and the constraint row is met
        {cmd:. clear}
        {cmd:. matrix C = (1, 1)}
        {cmd:. matrix M = I(2)}
        {cmd:. matrix b = (1 \ 1 \ 2)}
        {cmd:. quiet clspl2 general, b(b) c(C) model(M)}
        {cmd:. matlist e(x)'}
        {cmd:. quiet clspl2 general, b(b) c(C) model(M) r(10)}
        {cmd:. matlist e(x)'}
        {cmd:. display "iterations: " e(r)}

        * General problem with two nearly collinear constraint rows: rcond()
        * discards the small singular value (e(rank) = 1, e(rho) > 0)
        {cmd:. matrix C = (1, 1 \ 1, 1.000001)}
        {cmd:. matrix b = (2 \ 2.001)}
        {cmd:. quiet clspl2 general, b(b) c(C)}
        {cmd:. matlist e(x)'}
        {cmd:. quiet clspl2 general, b(b) c(C) rcond(1e-4)}
        {cmd:. matlist e(x)'}
        {cmd:. display e(rank) "  " e(rho)}

        * General problem: one budget row whose columns differ in magnitude by
        * a factor of 1000; the minimum-norm solution uses almost only the
        * large column, while scale equilibrates the columns (500 each), also
        * with bounds (x_2 <= 300)
        {cmd:. matrix C = (1000, 1)}
        {cmd:. matrix b = (1000)}
        {cmd:. quiet clspl2 general, b(b) c(C)}
        {cmd:. matlist e(x)'}
        {cmd:. quiet clspl2 general, b(b) c(C) scale}
        {cmd:. matlist e(x)'}
        {cmd:. quiet clspl2 general, b(b) c(C) lowerbound(0) upperbound(. 300) scale}
        {cmd:. matlist e(x)'}

        * AP (TM), based on known row and column sums of X (3 x 3), X to be estimated,
        * without and with non-negativity bounds
        {cmd:. clear}
        {cmd:. matrix b = (1 \ 10 \ 10 \ 1 \ 10 \ 10)}
        {cmd:. quiet clspl2 ap, b(b) m(3) p(3)}
        {cmd:. matlist e(x), format(%9.4f)}
        {cmd:. quiet clspl2 ap, b(b) m(3) p(3) lowerbound(0)}
        {cmd:. matlist e(x), format(%9.4f)}
        {cmd:. display "fixed: " e(n_fixed) ", residual = " %8.1e e(residual)}

        * Reading the results: CMLS (RP) with non-negative coefficients and a
        * (soft) sum of 1
        {cmd:. clear}
        {cmd:. set seed 11}
        {cmd:. quiet set obs 25}

{cmd:. quiet mata: D = rnormal(25, 3, 0, 1); y = D * (0.7 \ 0.4 \ -0.1) + 0.1 * rnormal(25, 1, 0, 1)}

{cmd:. quiet mata: (void) st_addvar("double", ("d1", "d2", "d3", "y")); st_store(., ("d1", "d2", "d3", "y"), (D, y))}
        {cmd:. matrix C = (1, 1, 1)}
        {cmd:. mata: st_matrix("b", 1 \ st_data(., "y"))}
        {cmd:. quiet clspl2 cmls, b(b) c(C) mod(d1 d2 d3) lowerbound(0)}
        {cmd:. matlist (e(x)' \ e(zhat)' \ e(zhat0)'), format(%9.4f)}

{cmd:. display "rho = " %6.4f e(rho) ", residual = " %6.4f e(residual) ", rank = " e(rank) ", fixed: " e(n_fixed)}

{cmd:. display "step1: " e(step1) ", rho: " e(rho_source) ", final: " e(final_status) ", solver: " e(solver)}

{cmd:. display "kkt_error = " %8.1e e(kkt_error) ", bound_error = " %8.1e e(bound_error) ", eq_error = " %8.1e e(eq_error)}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:clspl2} stores the following in {cmd:e()}:
{break}(developers may be interested in {cmd:. ereturn list, all})

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations{p_end}
{synopt:{cmd:e(r)}}number of refinement iterations performed in the first step
       {p_end}
{synopt:{cmd:e(rcond)}}relative cutoff on the singular values ({bf:0} - the
       default cutoff, {bf:-1} - the tolerance){p_end}
{synopt:{cmd:e(tolerance)}}tolerance of the estimator{p_end}
{synopt:{cmd:e(cond_tolerance)}}cutoff of the condition numbers
       ({cmd:condtolerance()}), reused by {cmd:estat corr}{p_end}
{synopt:{cmd:e(alpha)}}regularization parameter (weight) in the final convex
       program of the CLSP estimator; for {cmd:clspl2} always {bf:1} (added for
       compatibility with the Python-based {helpb clsp}){p_end}
{synopt:{cmd:e(rank)}}effective rank of {bf:A}{bf:Z} (the rank of
       {bf:A}ₖ){p_end}
{synopt:{cmd:e(rho)}}smallest residual norm ‖{bf:b} − {bf:w}*‖₂ within the
       numerical range of {bf:A} under the bounds (missing with
       {bf:nofinal}){p_end}
{synopt:{cmd:e(residual)}}residual norm ‖{bf:b} − {bf:A}{bf:z}‖₂{p_end}
{synopt:{cmd:e(kappaC)}}spectral condition number of [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:e(kappaB)}}spectral condition number of {bf:B} = {bf:A}[{bf:C},
       {bf:S}, {bf:0}]⁺{p_end}
{synopt:{cmd:e(kappaA)}}spectral condition number of {bf:A}{p_end}
{synopt:{cmd:e(rmsa)}}total RMSA of [{bf:C}, {bf:S}] (after
       {cmd:estat corr}){p_end}
{synopt:{cmd:e(r2_partial)}}R² for {bf:M} in {bf:A}{p_end}
{synopt:{cmd:e(nrmse)}}root mean square error calculated from {bf:A} and
       normalized by standard deviation (NRMSE){p_end}
{synopt:{cmd:e(nrmse_partial)}}root mean square error calculated from {bf:M} in
       {bf:A} and normalized by standard deviation (NRMSE){p_end}
{synopt:{cmd:e(slack_sign)}}{bf:1} if the slacks of {bf:S} are non-negative,
       {bf:0} otherwise{p_end}
{synopt:{cmd:e(scale)}}{bf:1} if the columns of {bf:A}{bf:Z} are equilibrated,
       {bf:0} otherwise{p_end}
{synopt:{cmd:e(n_fixed)}}number of components of {bf:z} in the final working set of
       Step 1 (fixed at a bound; a free component can also end at a bound){p_end}
{synopt:{cmd:e(kkt_error)}}KKT error of the bounded Step 1{p_end}
{synopt:{cmd:e(bound_error)}}largest bound violation of {bf:z}{p_end}
{synopt:{cmd:e(eq_error)}}equality error ‖{bf:A}ₖ{bf:z} − {bf:w}*‖₂ of
       Step 2 (missing with {bf:nofinal}){p_end}

{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(cmd)}}{cmd:clspl2}{p_end}
{synopt:{cmd:e(estat_cmd)}}program used to implement {cmd:estat}{p_end}
{synopt:{cmd:e(title)}}estimator title{p_end}
{synopt:{cmd:e(final)}}presence of the second step in estimation, {bf:True} or
       {bf:False}{p_end}
{synopt:{cmd:e(step1)}}status of Step 1 (e.g. {bf:converged}){p_end}
{synopt:{cmd:e(rho_source)}}source of {bf:w}* (e.g. {bf:pinv} or
       {bf:bvls}){p_end}
{synopt:{cmd:e(final_status)}}status of Step 2 (e.g. {bf:optimal},
       {bf:skipped}, or {bf:fallback: }{it:reason}){p_end}
{synopt:{cmd:e(solver)}}solver of Step 2 ({bf:dual Newton (Mata)} or
       {bf:none (anchor feasible)}){p_end}
{synopt:{cmd:e(seed)}}random seed in the Monte Carlo-based t-test{p_end}
{synopt:{cmd:e(distribution)}}distribution for generating simulated {bf:b}
            vectors in the Monte Carlo-based t-test{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:e(zhat0)}}vector of the unbounded first-step estimate
       {bf:A}ₖ⁺{bf:b}, the anchor of Step 2{p_end}
{synopt:{cmd:e(zhat)}}vector of the first-step estimate{p_end}
{synopt:{cmd:e(z)}}vector of the final solution. If the second step is
       disabled, it equals {bf:ẑ}{p_end}
{synopt:{cmd:e(x)}}m×p matrix or vector containing the variable component of
       {bf:z}{p_end}
{synopt:{cmd:e(y)}}vector containing the slack component of {bf:z}{p_end}
{synopt:{cmd:e(x_lb)}}vector of the lower bounds on {bf:x} (missing if
       unbounded){p_end}
{synopt:{cmd:e(x_ub)}}vector of the upper bounds on {bf:x} (missing if
       unbounded){p_end}
{synopt:{cmd:e(z_lower)}}lower bound of the diagnostic interval (confidence
       band) based on {it:κ}({bf:A}) for {bf:z}{p_end}
{synopt:{cmd:e(z_upper)}}upper bound of the diagnostic interval (confidence
       band) based on {it:κ}({bf:A}) for {bf:z}{p_end}
{synopt:{cmd:e(x_lower)}}lower bound of the diagnostic interval (confidence
       band) based on {it:κ}({bf:A}) for {bf:x}{p_end}
{synopt:{cmd:e(x_upper)}}upper bound of the diagnostic interval (confidence
       band) based on {it:κ}({bf:A}) for {bf:x}{p_end}
{synopt:{cmd:e(y_lower)}}lower bound of the diagnostic interval (confidence
       band) based on {it:κ}({bf:A}) for {bf:y}{p_end}
{synopt:{cmd:e(y_upper)}}upper bound of the diagnostic interval (confidence
       band) based on {it:κ}({bf:A}) for {bf:y}{p_end}

{p2col 5 23 26 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample{p_end}
{p2colreset}{...}

{pstd}
In addition to the above, the following is stored in {cmd:r()}:

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:r(inverse)}}type of the generalized inverse ({bf:Moore-Penrose} or
       {bf:Bott-Duffin}){p_end}
{synopt:{cmd:r(x_bounds)}}bounds on {bf:x} as displayed in the summary{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:r(rmsa_i)}}summary statistics for RMSA after dropping one row in
       [{bf:C}, {bf:S}] ({bf:i} indicates each row){p_end}
{synopt:{cmd:r(rmsa_dkappaC)}}summary statistics for changes in {bf:e(kappaC)}
       after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dkappaB)}}summary statistics for changes in {bf:e(kappaB)}
       after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dkappaA)}}summary statistics for changes in {bf:e(kappaA)}
       after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dnrmse)}}summary statistics for changes in {bf:e(nrmse)}
       after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dzhat)}}summary statistics for changes in {bf:e(zhat)}
       (L2 norm) after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dz)}}summary statistics for changes in {bf:e(z)}
       (L2 norm) after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(rmsa_dx)}}summary statistics for changes in {bf:e(x)}
       (L2 or Frobenius norm) after dropping one row in [{bf:C}, {bf:S}]{p_end}
{synopt:{cmd:r(z_lower)}}summary statistics for the lower bound of the
       diagnostic interval (confidence band) based on {it:κ}({bf:A}) for
       {bf:z}{p_end}
{synopt:{cmd:r(z_upper)}}summary statistics for the upper bound of the
       diagnostic interval (confidence band) based on {it:κ}({bf:A}) for
       {bf:z}{p_end}
{synopt:{cmd:r(x_lower)}}summary statistics for the lower bound of the
       diagnostic interval (confidence band) based on {it:κ}({bf:A}) for
       {bf:x}{p_end}
{synopt:{cmd:r(x_upper)}}summary statistics for the upper bound of the
       diagnostic interval (confidence band) based on {it:κ}({bf:A}) for
       {bf:x}{p_end}
{synopt:{cmd:r(y_lower)}}summary statistics for the lower bound of the
       diagnostic interval (confidence band) based on {it:κ}({bf:A}) for
       {bf:y}{p_end}
{synopt:{cmd:r(y_upper)}}summary statistics for the upper bound of the
       diagnostic interval (confidence band) based on {it:κ}({bf:A}) for
       {bf:y}{p_end}
{p2colreset}{...}

{pstd}
Note that results stored in r() are updated when the command is replayed and
will be replaced when any r-class command is run after the estimation command,
including {cmd:estat corr} and {cmd:estat ttest}.

{marker warnings}{...}
{title:Warnings and troubleshooting}

{pstd}
{cmd:clspl2} reports numerical problems as notes ({cmd:note: ...}). The
estimates are still returned after a note, and the outcome is recorded in
{cmd:e(step1)} (Step 1: {it:converged}, {it:bvls fallback} (the active set was
continued after {cmd:iterationlimit()} passes) or {it:not converged: <reason>})
and {cmd:e(final_status)} (Step 2: {it:optimal}, {it:fallback: <reason>} or
{it:skipped}), together with the achieved errors {cmd:e(kkt_error)},
{cmd:e(bound_error)} and {cmd:e(eq_error)}. A fit is usable as intended if
{cmd:e(step1)} is {it:converged} or {it:bvls fallback} and {cmd:e(final_status)}
does not start with {it:fallback}.

{pstd}
The notes, their meaning and remedies:

{phang}{bf:note: Bounded least-squares active set did not converge (iteration_limit); the active set was continued (<N> passes)}{p_end}
{pmore}The active-set method of the bounded Step 1 reached
{cmd:iterationlimit()} passes; it was continued, converged after {it:N} passes
and passed the KKT verification; {cmd:e(step1)} is {it:bvls fallback}.
{it:Remedy:} usually none, since the result is a verified bounded least-squares
solution. If the note occurs often, equilibrate the columns ({cmd:scale}) or
increase {cmd:iterationlimit()}.{p_end}

{phang}{bf:note: Bounded least-squares active set did not converge (<reason>); the last feasible estimate is kept}{p_end}
{pmore}The active-set method cycled ({it:cycle}), or its solution failed the KKT
verification ({it:KKT error … > tol_g = …}). {cmd:e(zhat)} is the last feasible
point of the active-set method: it satisfies the bounds but is not a verified
minimizer; {cmd:e(step1)} is {it:not converged: <reason>}, and
{cmd:e(kkt_error)} reports its KKT violation. Step 2 is still run, but its
target {bf:w}* is then not the bounded least-squares fit. {it:Remedy:} do not
use the estimate as a least-squares solution; equilibrate the columns with
{cmd:scale} (or rescale the columns and the bounds yourself), or discard
near-null directions with a larger {cmd:rcond()}.{p_end}

{phang}{bf:note: Step 2 failed (<reason>); falling back to zhat}{p_end}
{pmore}The solution of Step 2 was not accepted: the dual Newton method did not
converge ({it:dual Newton did not converge (‖B·u − c‖₂ = …)}), or its solution
failed the verification ({it:verification failed: …},
{it:objective … exceeds that of zhat, …}). The Step 1 estimate is returned
({cmd:e(z)} = {cmd:e(zhat)}), {cmd:e(final_status)} is {it:fallback: <reason>},
and {cmd:e(residual)} is that of {bf:ẑ}. {it:Remedy:} the Step 1 estimate
remains a (bounded) least-squares solution, and only the minimum-norm selection
is lost. Try {cmd:scale} or, for a nearly rank-deficient system, a larger
{cmd:rcond()}. Without active bounds or signed slacks and with a diagonal
{bf:Z}, Step 2 does not change {bf:ẑ}, and {cmd:nofinal} skips it.{p_end}

{phang}{bf:note: corr(): <N> of <k> refits failed (<reasons>)}{p_end}
{pmore}{it:N} of the {it:k} row-deletion refits of {cmd:estat corr} had a Step 1
that did not converge ({it:step1: …}) or a Step 2 fallback ({it:final: …}).
Their values are still included in the correlogram. {it:Remedy:} interpret the
affected rows with care; the causes are those of the notes above.{p_end}

{phang}{bf:note: ttest(): <N> of <S> refits failed (<reasons>)}{p_end}
{pmore}The same for the refits of {cmd:estat ttest, simulate}; their NRMSE
values are still included in the null sample. {it:Remedy:} as above.{p_end}

{phang}{bf:note: No M-block present in A; falling back to full NRMSE t-test.}{p_end}
{pmore}{cmd:estat ttest, partial} for a model without model rows; the test uses
the NRMSE of all rows. {it:Remedy:} omit {cmd:partial}.{p_end}

{phang}{bf:note: The NRMSE is not finite (sd(b) = 0); p-values are undefined (nan).}{p_end}
{pmore}The observed NRMSE or a value of the null sample is infinite, i.e.
sd({bf:b}) = 0 (the standard deviation of the right-hand side of the model rows
is 0 for {cmd:partial}); the p-values are missing, and so are the mean and the
standard deviation of the null sample if it is not finite. {it:Remedy:} expected
for a constant right-hand side; use {cmd:e(residual)} instead of the normalized
statistics.{p_end}

{phang}{bf:note: The null NRMSE sample has zero variance; p-values are undefined (nan).}{p_end}
{pmore}All values of the (finite) null sample are equal, e.g. for an exact fit,
so that no t statistic exists. {it:Remedy:} none; check the model.{p_end}

{marker limitations}{...}
{title:Limitations}

{phang}{c -} {bf:Soft constraint rows.} The rows of {bf:C} are least-squares
rows like those of {bf:M}: in an inconsistent system, they are traded off
against the model rows and are not met exactly. A hard-constraint mode is not
implemented. Exact restrictions are available only as bounds on {bf:x}
({cmd:lowerbound()}, {cmd:upperbound()}; box and sign restrictions, and equal
bounds to fix a value). A large row weight approximates a linear restriction at
the cost of a larger {it:κ}({bf:A}), and {cmd:r()} > 1 meets the constraint rows
exactly only by changing the estimator (see Step 1 in
{help clspl2##description:Description}).{p_end}
{phang}{c -} {bf:Signed slacks are not hard inequalities.} {cmd:slacksign}
restricts the sign of the slacks of {bf:S}, so that an inequality row is free on
its feasible side; on its infeasible side, it remains a least-squares
row.{p_end}
{phang}{c -} {bf:Step 2 needs active bounds.} Without active bounds or
{cmd:slacksign} and with a diagonal {bf:Z} (in particular, {bf:Z} = {bf:I}),
Step 2 returns {bf:ẑ} for every {it:α}, for consistent and inconsistent systems
alike.{p_end}
{phang}{c -} {bf:Numerical range.} All steps use {bf:A}ₖ, so that {it:ρ},
{cmd:e(rank)} and the estimate depend on the cutoff {cmd:rcond()}: a discarded
singular value is treated as an exact zero, even if the full system has an exact
solution, and {it:ρ} is the smallest residual only within the numerical range of
{bf:A}. {cmd:e(kappaA)} and the sensitivity bands are computed from {bf:A}
itself. The default cutoff √(max(rows, columns)·{it:ε}) grows with the number of
rows, so that duplicating rows can discard a direction near the cutoff: {bf:C} =
diag(1, 2.5·10⁻⁸) with {bf:b} = (1, 1)ᵀ gives {bf:x} = (1, 4·10⁷)ᵀ, but the same
rows stacked twice give (1, 0)ᵀ. Specify a numeric {cmd:rcond()} to compare fits
of different sizes on the same numerical range.{p_end}
{phang}{c -} {bf:Ill-conditioning is reported, not removed.} A singular value
above the cutoff is kept, and the estimate inherits its sensitivity: for {bf:M}
= diag(1, 10⁻⁶), changing {it:b}₂ from 10⁻⁶ to 2·10⁻⁶ changes {it:x}₂ from 1 to
2. {cmd:rcond(1e-5)} discards that direction ({it:x}₂ = 0 in both cases) at the
cost of a larger residual. Step 2 selects among solutions with the same fit and
does not regularize this sensitivity away; {cmd:e(kappaA)} and the sensitivity
bands show it.{p_end}
{phang}{c -} {bf:Which minimizer.} With bounds, Step 1 returns a bounded
least-squares minimizer on {bf:A}ₖ: its fitted vector is unique, but {bf:ẑ}
itself is unique only if the free columns have full column rank. The
minimum-norm (bounded) least-squares solution is obtained only by Step 2 with
{bf:Z} = {bf:I}.{p_end}
{phang}{c -} {bf:Units and r() > 1.} Multiplying {bf:C}, {bf:S}, {bf:M} and
{bf:b} by a common factor leaves the estimate unchanged for {cmd:r()} = 1 (with
{cmd:scale}), since the tolerances follow the scale of the problem. For
{cmd:r()} > 1 without {cmd:scale}, it does not: the refinement block {bf:Q} =
diag(−sign({bf:e})) has entries ±1 in any units, so that the minimum-norm
trade-off between {bf:x} and the residual slacks depends on the units of {bf:M}
and {bf:b}. With {cmd:scale}, the columns of {bf:Q} are equilibrated like the
others, and the estimate does not depend on a common factor.{p_end}
{phang}{c -} {bf:Scaling.} The tolerances are relative, but by default the
columns are not scaled, and columns of very different magnitude are hard for
both steps. In 30 random bounded regression problems ({cmd:lowerbound(0)}) for
each of three ranges of column scales, spanning 10¹², 10¹⁶ and 10²⁰, the bounded
Step 1 did not end with {it:converged} in 0, 8 and 9 problems, and Step 2 fell
back to {bf:ẑ} in 1, 11 and 8 problems; with {cmd:scale} (or with columns
rescaled to unit norm before the fit), there were no such failures. If no
singular values are discarded, scaling does not change the (bounded)
least-squares fit, but it changes the minimum-norm selection of underdetermined
problems, which is then made in the scaled variables.{p_end}
{phang}{c -} {bf:Heuristic diagnostics.} The t-tests compare the observed NRMSE
with the mean of a resampled or simulated null sample (for the bootstrap, close
to the observed value by construction); the sensitivity bands are
condition-weighted heuristics without statistical coverage; and the RMSA and the
correlogram describe the geometry of the constraint rows and the effect of
deleting them, not statistical significance. Diagnostic refits that failed are
counted but still included.{p_end}
{phang}{c -} {bf:Dense linear algebra and problem size.} All matrices are dense,
including the projector {bf:Z} of size ({it:n} + {it:s}) × ({it:n} + {it:s}),
which is stored also when it is the identity. Every solve computes a singular
value decomposition of {bf:A}{bf:Z} (in every refinement iteration), so that
time and memory grow quickly with the number of unknowns; {cmd:estat corr}
({it:k} refits), {cmd:estat ttest, simulate} ({cmd:samplesize()} refits)
multiply the cost.{p_end}

{marker whatsnew}{...}
{title:What's new in version 2.0.1}

{pstd}
Version 2.0.1 fixes the defects found in an external review:

{p 8 10 2}
- the bound tolerance of the bounded first step no longer has a floor of 1: it
is {bf:tolerance()}·max|{bf:b}|/max|{bf:A}·{bf:Z}| in the units of {bf:z} (so
that the fit no longer depends on the units of the data);

{p 8 10 2}
- with {bf:zerodiagonal}, a {bf:b()} with more rows than {bf:C} and {bf:M} is
an error (code 503) instead of being truncated;

{p 8 10 2}
- {cmd:estat corr} refits with the {bf:condtolerance()} of the fit (new
{cmd:e(cond_tolerance)});

{p 8 10 2}
- the error for an invalid {bf:z()} says whether its shape is wrong or it is
not symmetric and idempotent.

{p 8 10 2}
- the check that {bf:z()} is symmetric and idempotent is absolute, within {bf:tolerance()}
(a relative term of 1e-5 accepted e.g. {bf:z()} = 0.999995 with {bf:tolerance(1e-12)}).

{title:What's new in version 2.0.0}

{pstd}
Version 2.0.0 is a port of the CLSP 5.0 methodology of {bf:pyclsp} 5.0.0 and
{bf:rclsp} 3.0.0 at {it:α} = 1 to Mata (full parity: the results agree
with {bf:pyclsp} up to rounding):

{p 8 10 2}
- bounds on {bf:x} ({bf:lowerbound()}, {bf:upperbound()}) and non-negative
slacks ({bf:slacksign}) are enforced exactly in both steps (bounded-variable
least squares in Step 1, an exact dual semismooth Newton method in
Step 2);{p_end}
{p 8 10 2}
- the dual Newton method of Step 2 uses a regularized Newton direction and
the exact maximizer of the dual along it, rejects steps that leave the
multipliers unchanged, and solves the program on the identified face if the
multipliers stall in floating point, so that it converges also when the
solution lies on the bounds;{p_end}
{p 8 10 2}
- the singular values of {bf:A}{bf:Z} below a relative cutoff are discarded by
default ({bf:rcond(0)}); Step 2 is centered at {bf:ẑ}₀ and constrained to
{bf:A}ₖ{bf:z} = {bf:w}*, and its solution is verified;{p_end}
{p 8 10 2}
- new option {bf:scale}; new stored results: {cmd:e(rank)}, {cmd:e(rho)},
{cmd:e(residual)}, {cmd:e(zhat0)}, {cmd:e(x_lb)}, {cmd:e(x_ub)}, the statuses of
both steps, and the achieved errors;{p_end}
{p 8 10 2}
- the summary displays integers (iterations, rank, fixed variables) without
decimals, and the RMSA block only after {cmd:estat corr};{p_end}
{p 8 10 2}
- a fit with {bf:model()} only (no rows of {bf:C}) failed while labeling the
results, and {cmd:estat corr} failed after a fit with fewer than two rows of
{bf:C}; both are fixed;{p_end}
{p 8 10 2}
- an unknown option produces an error instead of being ignored,
{cmd:estat ttest} without a finite NRMSE sample (e.g. {bf:sd(b)} = 0) only a
note instead of the error "no observations", and a missing or older
{cmd:lclspl2.mlib} an error that names the library;{p_end}
{p 8 10 2}
- a command line with quotes (e.g. a quoted {bf:saving()} of
{helpb tmpinvl2}) is kept in {cmd:e(cmdline)} of a nested fit; it caused an
error or was truncated;{p_end}
{p 8 10 2}
- the library {cmd:lclspl2.mlib} is compiled for Stata 15.1.{p_end}

{title:Author}

{pstd}
{bf:Ilya Bolotov}
{break}Prague University of Economics and Business
{break}Prague, Czech Republic
{break}{browse "mailto:ilya.bolotov@vse.cz":ilya.bolotov@vse.cz}

{pstd}
    Thanks for citing this software and my works on the topic:

{p 8 8 2}
Bolotov, I. (2026). CLSPL2: Stata module providing Convex Least Squares
    Programming (CLSP) is a modular two-step estimator for solving
    underdetermined, ill-posed, or structurally constrained least-squares
    problems. Available from
    {browse "https://ideas.repec.org/c/boc/bocode/s459695.html"}.

{p 8 8 2}
    Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step
    Convex Optimization-Based Estimator for Ill-Posed Problems. Mathematics,
    13, 3476. Available from {browse "https://doi.org/10.3390/math13213476"}.
                                                                                
