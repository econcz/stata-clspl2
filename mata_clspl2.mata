* version 2.0.1  02dec2026

version 15.1
clear all

loc RS        real scalar
loc RV        real colvector
loc RM        real matrix
loc SS        string scalar
loc TM        transmorphic matrix
loc CC        class
loc VV        void

loc version   "version 15.1:"

mata:
mata set matastrict on

`CC' CLSPL2                                                        /* class   */
{
	public:
		`RS' rcond, tolerance, iteration_limit, slack_sign, scale, r, r_max, ///
		     rank, final, alpha, rho, residual, kappaC, kappaB, kappaA,      ///
		     rmsa, rmsa_failures, r2_partial, nrmse, nrmse_partial,          ///
		     nrmse_ttest_failures, seed, m, p, i, j, zero_diagonal, tol_v,   ///
		     kkt_error, bound_error, eq_error, n_fixed, cond_tolerance
		`SS' problem, distribution, step1, rho_source, final_status,       ///
		     solver, retry, polish, nrmse_ttest_key
		`RV' b, x_lb, x_ub, zhat, zhat0, sv_discarded, fixed, fixed_at, z, ///
		     y, rmsa_i, rmsa_dkappaC, rmsa_dkappaB, rmsa_dkappaA,          ///
		     rmsa_dnrmse, rmsa_dzhat, rmsa_dz, rmsa_dx, nrmse_ttest,       ///
		     z_lower, z_upper, y_lower, y_upper
		`RM' A, A_base, C_idx, S_idx, Z, x, x_lower, x_upper
		`TM' corr(), ttest()
		`SS' x_bounds(), inverse()
		`VV' new(), canonize(), solve()
	private:
		`RS' quiet
		`RS' cond(), whole(), nrmse_(), r2_(), popsd(), allclose(),       ///
		     fnorm(), step2(), exact_step()
		`RV' clip(), in_Z(), rnorm_(), runif_(), rlapl_()
		`RM' pinv_()
		`SS' fmt(), refit_failure()
		`VV' bvls(), refit(), warn(), svd_()
}

`VV' CLSPL2::new()                                                 /* public  */
{
	/*

		(void) new()

		class constructor: default order and values of member variables

		The class CLSPL2 stores a Convex Least Squares Programming (CLSP)
		problem in its canonical form A·z = b and the results of its two-step
		estimation. It implements the methodology of pyclsp 5.0.0 for α = 1
		(Ridge), the only case that needs no external convex solver. All rows
		of A, the constraint rows C included, are least-squares rows; only the
		bounds on x and the signs of the S slacks are enforced exactly.

		Step 1 computes zhat0 = A_k⁺·b from one SVD of A·Z (A·Z·D with column
		scaling), where A_k keeps the singular values above the cutoff
		`rcond`. With bounds on x or signed slacks, zhat solves the bounded
		least-squares problem on A_k by an active-set BVLS method, verified by
		the KKT conditions. If r > 1, the slack block Q is rebuilt from the
		signs of the residuals of the M rows and the estimate is refined.

		Step 2 (final = 1) returns the minimizer of ‖z − zhat0‖₂ subject to
		A_k·z = w* = A_k·zhat and to the bounds: the anchor zhat0 (clipped to
		the bounds) if it is feasible, otherwise the solution of a semismooth
		Newton method on the dual. The result is verified as in pyclsp
		(bounds, ‖A_k·z − w*‖₂, the error in the units of z and the objective
		compared with that of zhat); a failed verification falls back to zhat.

		corr() and ttest() provide the row-deletion correlogram of the
		constraint rows and bootstrap or Monte Carlo t-tests on the NRMSE.

		Attributes:
		----
		this.A : real matrix
		    Canonical design matrix [C, S, 0 \ M, 0, Q].

		this.A_base : real matrix
		    A without Q (the fit specification), from which every solve()
		    starts, also in the refits of corr() and ttest().

		this.C_idx : real matrix
		    Numbers of rows and columns (k, n) of the C block.

		this.S_idx : real matrix
		    First and last column of the S block in A (no S if last < first).

		this.b : real colvector
		    Right-hand side of A·z = b (b_C, then b_M).

		this.Z : real matrix
		    Symmetric idempotent matrix (projector) of the Bott–Duffin
		    inverse; the identity (Moore–Penrose) by default.

		this.rcond : real scalar
		    Relative cutoff on the singular values of A·Z that defines A_k:
		    0 (default) for sqrt(max(rows, cols)·ε), −1 for `tolerance` or a
		    number in (0, 1).

		this.tolerance : real scalar
		    Tolerance of the bounds and the KKT check of BVLS, of the
		    convergence of r > 1 and of the verification of Step 2
		    (tol_v = sqrt(tolerance)·s_u).

		this.cond_tolerance : real scalar
		    Relative singular-value cutoff of the condition numbers (. for
		    1e-14), reused by the refits of corr().

		this.iteration_limit : real scalar
		    Limit of the BVLS passes (continued beyond it with a note) and of
		    the iterations for r > 1.

		this.x_lb, this.x_ub : real colvector
		    Bounds on x (−maxdouble() and maxdouble() for an unbounded side).

		this.slack_sign, this.scale : real scalar
		    Whether the slacks of S are ≥ 0, and whether the columns of A·Z
		    are equilibrated in both steps.

		this.zhat0, this.zhat : real colvector
		    Unbounded and (bounded) Step 1 estimates; zhat0 is the anchor of
		    Step 2.

		this.fixed, this.fixed_at, this.n_fixed : real colvector, real scalar
		    Final working set of BVLS (the variables fixed at a bound), the
		    pass at which each was fixed (0 = free) and its size; it is not
		    the set of binding bounds.

		this.rank, this.sv_discarded : real scalar, real colvector
		    Effective rank of A·Z and the discarded singular values.

		this.z, this.x, this.y : real colvector, real matrix, real colvector
		    Final solution, its variable part (m × p if p is set, else a
		    column) and its slack part (y, then y_res).

		this.rho, this.residual : real scalar
		    ρ = ‖b − w*‖₂ on the retained system A_k, and ‖b − A·z‖₂ on the
		    original A.

		this.step1, this.rho_source, this.final_status, this.solver,
		this.retry, this.polish, this.tol_v, this.kkt_error, this.bound_error,
		this.eq_error : status of the last solve.

		this.kappaC, this.kappaB, this.kappaA : real scalar
		    Condition numbers of C_canon, B^(r) = A·pinv(C_canon) and A^(r).

		this.rmsa, this.rmsa_i, this.rmsa_d*, this.rmsa_failures :
		    correlogram of corr() and the number of its failed refits.

		this.r2_partial, this.nrmse, this.nrmse_partial : goodness of fit
		    (NRMSE missing if sd(b) = 0).

		this.nrmse_ttest, this.nrmse_ttest_failures : real colvector, scalar
		    NRMSE sample generated by ttest() under H₀ and the number of its
		    failed refits.

		this.z_lower, this.z_upper, this.x_*, this.y_* : sensitivity bands
		    z ∓ |z|·κ(A)·‖b − A·z‖₂ / ‖b‖₂ (missing if b = 0).

		this.seed, this.distribution : Monte Carlo settings of ttest().
	*/
	// default values of member variables
	this.A                    = /* design matrix, [C|S;M|Q] */ J(0,0,.)
	this.A_base               = /* design matrix without Q  */ J(0,0,.)
	this.C_idx                = /* size  of the C block     */ J(1,2,.)
	this.S_idx                = /* columns of the S block   */ J(1,2,.)
	this.b                    = /* right-hand side          */ J(0,1,.)
	this.Z                    = /* B-D subspace matrix      */ J(0,0,.)
	this.problem              = /* fit specification        */ ""
	this.m                    =                                .
	this.p                    =                                .
	this.i                    =                                1
	this.j                    =                                1
	this.zero_diagonal        =                                0
	this.rcond                = /* cutoff (0: default)      */ 0
	this.tolerance            =                                sqrt(epsilon(1))
	this.cond_tolerance       = /* cutoff of κ (.: 1e-14)   */ .
	this.iteration_limit      = /* limit  of iterations     */ 50
	this.x_lb                 = /* lower bounds on x        */ J(0,1,.)
	this.x_ub                 = /* upper bounds on x        */ J(0,1,.)
	this.slack_sign           = /* S slacks ≥ 0             */ 0
	this.scale                = /* column scaling           */ 0
	this.r                    = /* number of iterations     */ 0
	this.r_max                = /* requested iterations     */ 1
	this.zhat                 = /* first-step estimate      */ J(0,1,.)
	this.zhat0                = /* unbounded estimate       */ J(0,1,.)
	this.rank                 = /* effective rank of A·Z    */ .
	this.sv_discarded         = /* discarded sing. values   */ J(0,1,.)
	this.fixed                = /* fixed components of z    */ J(0,1,.)
	this.fixed_at             = /* pass of fixing           */ J(0,1,.)
	this.n_fixed              =                                0
	this.final                = /* inclusion of second step */ 1
	this.alpha                = /* regularization parameter */ 1.0
	this.z                    = /* final solution           */ J(0,1,.)
	this.rho                  = /* min. residual norm       */ .
	this.residual             = /* residual norm of z       */ .
	this.step1                = /* solver statuses          */ ""
	this.rho_source           =                                ""
	this.final_status         =                                ""
	this.solver               =                                ""
	this.retry                =                                ""
	this.polish               =                                ""
	this.tol_v                =                                .
	this.kkt_error            =                                .
	this.bound_error          =                                .
	this.eq_error             =                                .
	this.x                    = /* variable component of z  */ J(0,0,.)
	this.y                    = /* slack component of z     */ J(0,1,.)
	this.kappaC               = /* spectral κ() for C_canon */ .
	this.kappaB               = /* spectral κ() for B^(r)   */ .
	this.kappaA               = /* spectral κ() for A^(r)   */ .
	this.rmsa                 = /* total RMSA               */ .
	this.rmsa_i               = /* list of row RMSA         */ J(0,1,.)
	this.rmsa_dkappaC         = /* list of Δκ(C)            */ J(0,1,.)
	this.rmsa_dkappaB         = /* list of Δκ(B)            */ J(0,1,.)
	this.rmsa_dkappaA         = /* list of Δκ(A)            */ J(0,1,.)
	this.rmsa_dnrmse          = /* list of ΔNRMSE           */ J(0,1,.)
	this.rmsa_dzhat           = /* list of Δzhat            */ J(0,1,.)
	this.rmsa_dz              = /* list of Δz               */ J(0,1,.)
	this.rmsa_dx              = /* list of Δx               */ J(0,1,.)
	this.rmsa_failures        = /* failed refits            */ 0
	this.r2_partial           = /* R^2   for the M block    */ .
	this.nrmse                = /* NRMSE for A              */ .
	this.nrmse_partial        = /* NRMSE for the M block    */ .
	this.nrmse_ttest          = /* list of NRMSE            */ J(0,1,.)
	this.nrmse_ttest_key      = /* key of nrmse_ttest       */ ""
	this.nrmse_ttest_failures = /* failed refits            */ 0
	this.z_lower              = /* lower sensitivity band   */ J(0,1,.)
	this.z_upper              = /* upper sensitivity band   */ J(0,1,.)
	this.x_lower              = /* lower sensitivity band   */ J(0,0,.)
	this.x_upper              = /* upper sensitivity band   */ J(0,0,.)
	this.y_lower              = /* lower sensitivity band   */ J(0,1,.)
	this.y_upper              = /* upper sensitivity band   */ J(0,1,.)
	this.seed                 = /* Monte Carlo              */ 123456789
	this.distribution         =                                "normal"
	this.quiet                = /* no notes (refits)        */ 0
}

`VV' CLSPL2::canonize(|`SS' problem, `RM' C0, `RM' S0, `RM' M0, `RM' Q0, `RV' b,
									 `RS' m, `RS' p, `RS' i, `RS' j,
									 `RS' zero_diagonal)           /* public  */
{
	/*

		(void) canonize()

		This method assembles the canonical matrix A = [C, S, 0 \ M, 0, Q]
		from the supplied or generated blocks C, S, M and Q and sets the
		right-hand side b. solve() calls it for every new specification, and
		it stores the fit specification (A without Q, problem, m, p, i, j,
		zero_diagonal) for later solves.

		Parameters:
		----
		problem : string scalar
		    Structural template, matched by a substring of the lower-cased
		    string. One of:
		    - "ap"   or "tm" : allocation (tabular matrix) problem, AP (TM).
		    - "cmls" or "rp" : constrained-model least squares (regression
		                       problem); both C and M are required.
		    - ""     or other: general problem (C and/or M supplied).

		C, S, M : real matrix
		    Blocks of A; a missing block is a zero block of conformable size.

		Q : real matrix
		    Residual slack matrix of the M rows (r > 1); J(0,0,.) by default.

		b : real colvector
		    Right-hand side, with as many rows as A. Required. With
		    zero_diagonal, it holds the C and M rows only (the zeros of the
		    diagonal rows are appended).

		m, p : real scalar
		    Dimensions of X ∈ ℝ^{m×p}: required for "ap"; for other problems,
		    they only shape x (m·p must match the number of columns).

		i, j : real scalar, default = 1
		    Group sizes of the row and column sums in AP problems (each sum
		    covers i consecutive rows or j consecutive columns of X).

		zero_diagonal : real scalar
		    If 1, appends the rows x_kk = 0 to M (all rows are kept: a known
		    diagonal cell and its row x_kk = 0 are both least-squares rows).

		Returns
		----
		N/A, updates this.A, this.A_base, this.C_idx, this.S_idx, this.b and
		the fit specification
	*/
	`RS' M_flag, k, n_col, n_mp, ap, zd
	`RM' row_groups, col_groups, M_diag, C, S, M, Q
	C  = C0; S = S0; M = M0; Q = Q0                    // local copies: Mata
	i  = i < . ? i : 1                                 // passes by address
	j  = j < . ? j : 1
	ap = regexm(strlower(problem), "ap|tm")
	zd = zero_diagonal < . ? zero_diagonal : 0

	// (b) Ensure the right-hand side is defined and set `this.b`
	if (rows(b) == 0 | cols(b) == 0) {
		errprintf("Right-hand side vector b must be provided.\n")
		exit(198)
	}
	this.b = colshape(b, 1)

	// (A) Option 1. AP (TM) problems with an optional zero diagonal
	if (ap) {
		if (m >= . | p >= .) {
			errprintf("Both m and p must be specified.\n")
			exit(198)
		}
		m = this.whole(m, "m"); p = this.whole(p, "p")
		i = this.whole(i, "i"); j = this.whole(j, "j")
		if (mod(m, i) != 0) {
			errprintf("m = " + strofreal(m) + " must be divisible by "         +
			          "i = " + strofreal(i) + ".\n")
			exit(503)
		}
		if (mod(p, j) != 0) {
			errprintf("p = " + strofreal(p) + " must be divisible by "         +
			          "j = " + strofreal(j) + ".\n")
			exit(503)
		}
		/* the row- and column-sum rows of X (Kronecker products)          */
		row_groups = (I(trunc(m / i)) # J(1, i, 1)) # J(1, p, 1)
		col_groups =  J(1, m, 1) # (I(trunc(p / j)) # J(1, j, 1))
		if (rows(C) & cols(C)) {
			if (cols(C) != cols(row_groups)) {
				errprintf("C must have " + strofreal(cols(row_groups))         +
				          " columns.\n")
				exit(503)
			}
		}
		C = (rows(C) & cols(C) ? row_groups \ col_groups \ C
			                   : row_groups \ col_groups)
		/* append an optional identity matrix to M, keep all rows (each one   */
		/* is a least-squares row: a known cell and x_kk = 0 are both kept)   */
		if (zd) {
			M_flag = rows(M) == 0 | cols(M) == 0
			M_diag = J(min((m, p)),m * p,0)
			for (k = 1; k <= min((m, p)); k++) {
				M_diag[k, (k - 1) * p + k] = 1
			}
			/* b holds the C and M rows only; the zeros are appended here    */
			if (rows(this.b) != rows(C) + (M_flag ? 0 : rows(M))) {
				errprintf("b must have " +
				          strofreal(rows(C) + (M_flag ? 0 : rows(M))) +
				          " rows (C and M; the " + strofreal(min((m, p))) +
				          " zero-diagonal rows are appended), got " +
				          strofreal(rows(this.b)) + ".\n")
				exit(503)
			}
			M      = M_flag ? M_diag : M \ M_diag
			this.b = this.b[1::min((rows(C), rows(this.b)))]                  \
			         (M_flag ? J(min((m, p)),1,0)
			                 : (rows(this.b) > rows(C)
			                    ? this.b[|rows(C)+1\.|] : J(0,1,.))            \
			                   J(min((m, p)),1,0))
		}
	}

	// (A) Option 2. CMLS and RP problems
	if (regexm(strlower(problem), "cmls|rp")) {
		if (rows(C) == 0 | cols(C) == 0 | rows(M) == 0 | cols(M) == 0) {
			errprintf("Both C and M must be provided.\n")
			exit(198)
		}
	}

	// (A) Option 3. General problems
	if ((rows(C) == 0 | cols(C) == 0) & (rows(M) == 0 | cols(M) == 0)) {
		errprintf("At least one of C or M must be provided.\n")
		exit(198)
	}

	// (A) Convert missing blocks to conformable zero matrices
	n_col = rows(C) & cols(C) ? cols(C) : cols(M)
	C     = rows(C) & cols(C) ? C       : J(0,      n_col,0)
	M     = rows(M) & cols(M) ? M       : J(0,      n_col,0)
	S     = rows(S) & cols(S) ? S       : J(rows(C),0,    0)
	Q     = rows(Q) & cols(Q) ? Q       : J(rows(M),0,    0)
	if (rows(C) != rows(S)) {
		errprintf("C and S must have the same number of rows: "                +
		          strofreal(rows(C)) + " vs " + strofreal(rows(S)) + ".\n")
		exit(503)
	}
	if (cols(C) != cols(M)) {
		errprintf("C and M must have the same number of columns: "             +
		          strofreal(cols(C)) + " vs " + strofreal(cols(M)) + ".\n")
		exit(503)
	}
	if (rows(M) != rows(Q)) {                          // also Q without M
		errprintf("M and Q must have the same number of rows: "                +
		          strofreal(rows(M)) + " vs " + strofreal(rows(Q)) + ".\n")
		exit(503)
	}
	// (spec) m, p of other problems only shape x: m·p = number of columns
	if (! ap) {
		if (m < .) m = this.whole(m, "m")              // whole numbers ≥ 1
		if (p < .) p = this.whole(p, "p")
		n_mp = (m < . ? m : 1) * (p < . ? p : 1)
		if (mod(n_col, n_mp) != 0 | (m < . & p < . & n_mp != n_col)) {
			errprintf("m = " + (m < . ? strofreal(m) : "None") + " and p = "   +
			          (p < . ? strofreal(p) : "None") + " do not match the "   +
			          strofreal(n_col) + " columns of C and M (x is m × p).\n")
			exit(503)
		}
	}

	// (A) Pad C and Q with zeros and set `this.A`, `C_idx` and `S_idx`
	this.A     = C,S,J(rows(C),cols(Q),0) \ M,J(rows(M),cols(S),0),Q
	if (rows(this.A) != rows(this.b)) {                // checked here, also if
		errprintf("The matrix A and vector b must have the same number of "    +
		          "rows: A has " + strofreal(rows(this.A)) + ", but b has "    +
		          strofreal(rows(this.b)) + ".\n")     // called directly
		exit(503)
	}
	if (hasmissing(this.A) | hasmissing(this.b)) {
		errprintf("C, S, M, Q and b must be finite (no NaN or inf).\n")
		exit(504)
	}
	this.C_idx = rows(C), cols(C)
	this.S_idx = cols(C) + 1, cols(C) + cols(S)

	// (A_base), (spec) Store the specification for later solves
	this.A_base        = this.A
	this.problem       = problem
	this.m             = m
	this.p             = p
	this.i             = i
	this.j             = j
	this.zero_diagonal = zd
}

`VV' CLSPL2::solve(|`SS' problem, `RM' C, `RM' S, `RM' M, `RV' b,
								  `RS' m, `RS' p, `RS' i, `RS' j,
								  `RS' zero_diagonal,     `RS' r, `RM' Z,
								  `RS' rcond,             `RS' tolerance,
								  `RS' iteration_limit,
								  `RS' final,
								  `RS' cond_tolerance,
								  `RV' lb,                `RV' ub,
								  `RS' slack_sign,        `RS' scale)
								                                   /* public  */
{
	/*

		(void) solve()

		This method estimates the CLSP problem at α = 1 (Step 1, then Step 2
		if final = 1) and computes the condition numbers, the goodness of fit
		and the sensitivity bands.

		Parameters:
		----
		problem, C, S, M, b, m, p, i, j, zero_diagonal :
		    The fit specification (see canonize()). If C, M and (m, p) are all
		    missing, the stored A is reused (with a new b, if given).

		r : real scalar, default = 1
		    Number of refinement iterations (r > 1 rebuilds the slack block Q
		    from the signs of the residuals of the M rows).

		Z : real matrix
		    Symmetric idempotent matrix (J(0,0,.): the stored or the identity).

		rcond : real scalar
		    Relative singular-value cutoff of A_k: 0 for sqrt(max(rows, cols)·ε)
		    (default), −1 for `tolerance` or a number in (0, 1); . keeps the
		    stored value.

		tolerance, iteration_limit, final : real scalar
		    Tolerance (> 0), limit of the BVLS passes and of r (whole ≥ 1) and
		    inclusion of Step 2 (0 or 1); . keeps the stored value.

		cond_tolerance : real scalar
		    Singular-value cutoff of the condition numbers (. for 1e-14).

		lb, ub : real colvector
		    Bounds on x, of length 1 or one per element of x (a column shared
		    by C and M; . for an unbounded side); J(0,1,.) for no bounds. The
		    slacks are restricted by slack_sign only.

		slack_sign, scale : real scalar
		    Signed slacks of S (≥ 0) and column scaling (0 or 1); . keeps the
		    stored value.

		Returns
		----
		N/A, updates the estimates, the status and the diagnostics
	*/
	`RS' k, n_x, n_col, n_iter, nrmse_prev, Z_delta, bounded, Z_diag, cut,
	     a_max, s_z, n_b, f_eq, f_b, s_u, f_hat, f_tol, tol_a, tol_ve,
	     tol_ae, e_w, e_b, e_s, f_fin, ok, i_s, n_lb, n_ub
	`RV' lb_z, ub_z, d, lb_u, ub_u, sv, keep, u0, u_hat, e, w, u_c, z_fin,
	     d_u, tol_b, free, res, b_M, lbv, ubv
	`RM' AZ, AZd, U, Vt, U_k, V_k, A_k, Q, M_blk, C_canon
	`SS' reason
	`TM' fix, fat

	// (rmsa), (nrmse_ttest) Reset previous diagnostics
	this.rmsa         = .; this.rmsa_i       = J(0,1,.)
	this.rmsa_dkappaC = J(0,1,.); this.rmsa_dkappaB = J(0,1,.)
	this.rmsa_dkappaA = J(0,1,.); this.rmsa_dnrmse  = J(0,1,.)
	this.rmsa_dzhat   = J(0,1,.); this.rmsa_dz      = J(0,1,.)
	this.rmsa_dx      = J(0,1,.); this.nrmse_ttest  = J(0,1,.)
	this.nrmse_ttest_key = ""
	this.rmsa_failures   = 0; this.nrmse_ttest_failures = 0

	// (controls) Scalar options, validated before any use
	if (final         < . & final         != 0 & final         != 1) {
		errprintf("final must be None, True or False.\n")
		exit(198)
	}
	if (slack_sign    < . & slack_sign    != 0 & slack_sign    != 1) {
		errprintf("slack_sign must be None, True or False.\n")
		exit(198)
	}
	if (scale         < . & scale         != 0 & scale         != 1) {
		errprintf("scale must be None, True or False.\n")
		exit(198)
	}
	if (cond_tolerance < . & (cond_tolerance < 0 | cond_tolerance >= 1)) {
		errprintf("cond_tolerance must be None or a finite number in "         +
		          "[0, 1).\n")
		exit(198)
	}
	// kept for the refits of corr() (.: the internal cutoff)
	this.cond_tolerance = cond_tolerance

	// (A), (b) Construct a conformable canonical form for the CLSP estimator
	if ((rows(C) & cols(C)) | (rows(M) & cols(M)) | (m < . & p < .)) {
		this.canonize(problem, C, S, M, J(0,0,.), b, m, p, i, j,
		              zero_diagonal)
	} else if (rows(this.A_base) == 0 & cols(this.A_base) == 0) {
		errprintf("At least one of C, M, m, or p must be provided.\n")
		exit(198)
	} else if (rows(b) & cols(b)) {                    // stored A, new b
		if (rows(this.A_base) != rows(colshape(b, 1))) {
			errprintf("The matrix A and vector b must have the same number "   +
			          "of rows: A has " + strofreal(rows(this.A_base))         +
			          ", but b has " + strofreal(rows(colshape(b, 1))) + ".\n")
			exit(503)
		}
		this.b = colshape(b, 1)
	}
	this.A = this.A_base                               // A without Q
	if (rows(this.A) != rows(this.b)) {
		errprintf("The matrix A and vector b must have the same number of "    +
		          "rows: A has " + strofreal(rows(this.A)) + ", but b has "    +
		          strofreal(rows(this.b)) + ".\n")
		exit(503)
	}
	k     = this.C_idx[1]                              // rows    of C
	n_x   = this.C_idx[2]                              // columns of C

	// (zhat) (Iterated if r > 1) first-step estimate
	r     = r < . ? r : 1
	if (r < 1 | r != trunc(r)) {
		errprintf("Number of refinement iterations r must be ≥ 1.\n")
		exit(198)
	}
	n_col = cols(this.A)
	     if (rows(Z) & cols(Z))   this.Z = Z
	else if (rows(this.Z) == 0)   this.Z = I(n_col)
	else                          this.Z = this.Z[1::min((n_col,rows(this.Z))),
	                                              1..min((n_col,cols(this.Z)))]
	if (hasmissing(this.A) | hasmissing(this.b) | hasmissing(this.Z)) {
		errprintf("C, S, M, b and Z must be finite (no NaN or inf).\n")
		exit(504)
	}
	if (rcond < .) {
		if (! (rcond == 0 | rcond == -1 | (rcond > 0 & rcond < 1))) {
			errprintf("rcond must be 0 (default cutoff), -1 (tolerance) or "   +
			          "a finite number in (0, 1).\n")
			exit(198)
		}
		this.rcond = rcond
	}
	if (tolerance < .) {
		if (tolerance <= 0) {
			errprintf("tolerance must be a finite positive number.\n")
			exit(198)
		}
		this.tolerance = tolerance
	}
	if (iteration_limit < .) {
		if (iteration_limit < 1 | iteration_limit != trunc(iteration_limit)) {
			errprintf("iteration_limit must be a positive whole number.\n")
			exit(198)
		}
		this.iteration_limit = iteration_limit
	}
	if (slack_sign < .)  this.slack_sign = slack_sign
	if (scale      < .)  this.scale      = scale
	if (rows(this.Z) != cols(this.Z) | rows(this.Z) != n_col) {
		errprintf("Matrix Z must be symmetric, idempotent and match the "      +
		          "number of columns in A: expected ("                         +
		          strofreal(n_col) + ", " + strofreal(n_col) + "), got ("      +
		          strofreal(rows(this.Z)) + ", "                               +
		          strofreal(cols(this.Z)) + ").\n")
		exit(503)
	}
	/* the test is absolute (rtol = 0), since the entries of a projector are
	   at most 1 in absolute value; rtol = 1e-5 accepted e.g. Z = 0.999995
	   with tolerance(1e-12)                                                 */
	if (! this.allclose(this.Z, this.Z',          this.tolerance, 0)       |
	    ! this.allclose(this.Z * this.Z, this.Z,  this.tolerance, 0)) {
		errprintf("Matrix Z must be symmetric, idempotent and match the "      +
		          "number of columns in A: Z is (" + strofreal(n_col) + ", "   +
		          strofreal(n_col) + ") but not symmetric and idempotent "     +
		          "(within tolerance).\n")
		exit(503)
	}
	// (x_lb), (x_ub) Bounds on x and, if signed, on the S-block slacks
	lbv = rows(lb) & cols(lb) ? colshape(lb, 1) : J(1,1,.)  // local copies
	ubv = rows(ub) & cols(ub) ? colshape(ub, 1) : J(1,1,.)
	if (! ((rows(lbv) == 1 | rows(lbv) == n_x)                             &
	       (rows(ubv) == 1 | rows(ubv) == n_x))) {
		errprintf("bounds must be None, a (lo, hi) pair, or a sequence of "    +
		          strofreal(n_x) + " (or 1) (lo, hi) pairs with lo ≤ hi.\n")
		exit(503)
	}
	this.x_lb = rows(lbv) == 1 ? J(n_x,1,lbv) : lbv
	this.x_ub = rows(ubv) == 1 ? J(n_x,1,ubv) : ubv
	n_lb = rows(this.x_lb); n_ub = rows(this.x_ub)
	for (i_s = 1; i_s <= n_lb; i_s++) {                // . or -maxdouble(): no
		if (this.x_lb[i_s] >= . | this.x_lb[i_s] <= -maxdouble())
			this.x_lb[i_s] = -maxdouble()              // lower bound
	}
	for (i_s = 1; i_s <= n_ub; i_s++) {
		if (this.x_ub[i_s] >= . | this.x_ub[i_s] >=  maxdouble())
			this.x_ub[i_s] =  maxdouble()
	}
	if (any(this.x_lb :> this.x_ub)) {
		errprintf("bounds must be None, a (lo, hi) pair, or a sequence of "    +
		          strofreal(n_x) + " (or 1) (lo, hi) pairs with lo ≤ hi.\n")
		exit(503)
	}
	lb_z = J(n_col,1,-maxdouble())                     // bounds on z
	ub_z = J(n_col,1, maxdouble())
	if (n_x) {
		lb_z[1::n_x] = this.x_lb
		ub_z[1::n_x] = this.x_ub
	}
	if (this.slack_sign & this.S_idx[2] >= this.S_idx[1])
		lb_z[this.S_idx[1]::this.S_idx[2]] = J(this.S_idx[2]-this.S_idx[1]+1,
		                                       1, 0)
	bounded = any(lb_z :> -maxdouble()) | any(ub_z :< maxdouble())
	Z_diag  = this.allclose(this.Z, diag(diagonal(this.Z)), this.tolerance)
	if (bounded & ! Z_diag) {
		errprintf("bounds require a diagonal (0/1) Z.\n")
		exit(198)
	}
	if (bounded & any((diagonal(this.Z) :< 0.5)                           :&
	                  ((lb_z :> 0) :| (ub_z :< 0)))) {
		errprintf("bounds conflict with Z: a coordinate excluded by Z "     +
		          "(Z_jj = 0) is 0, but its bounds exclude 0.\n")
		exit(198)
	}
	if (this.scale & ! Z_diag) {
		errprintf("scale requires a diagonal (0/1) Z.\n")
		exit(198)
	}

	// (zhat) Bounded least squares on A_k, iterated if r > 1
	this.r_max = r
	for (n_iter = 1; n_iter <= (rows(this.A) > k ? r : 1); n_iter++) {
		// save NRMSE from the previous step, construct Q and Z
		if (n_iter > 1) {
			nrmse_prev = this.nrmse_(this.b - this.A * this.zhat, this.b)
			e          = this.b[|k+1\.|] - this.A[|k+1,1\.,n_x|]              *
			             this.zhat[1::n_x]                 // e_M = b_M − M·x
			e          = e :* (abs(e) :> this.tolerance                        *
			             max((norm(this.b), norm(this.A[|k+1,1\.,n_x|]        *
			             this.zhat[1::n_x]))))             // rounding noise: 0
			Q          = diag(-sign(e))
			this.A     = this.A_base[., 1..this.S_idx[2]],
			             (J(k, cols(Q), 0) \ Q)
			Z_delta    = cols(this.A) - rows(this.Z)
			if (Z_delta > 0) {                         // augment Z by I
				this.Z = this.Z, J(rows(this.Z),Z_delta,0)                     \
				         J(Z_delta,cols(this.Z),0), I(Z_delta)
				lb_z   = lb_z \ J(Z_delta,1,-maxdouble())
				ub_z   = ub_z \ J(Z_delta,1, maxdouble())
			}
		}
		// (optional) column scaling D = diag(d), u = D⁻¹·z
		AZ   = this.A * this.Z
		d    = this.scale ? sqrt(colsum(AZ:^2))' : J(cols(this.A),1,1)
		d    = this.scale ? 1 :/ (d + (d :<= 0)) : d
		lb_u = lb_z; ub_u = ub_z                       // bounds on u
		for (i_s = 1; i_s <= rows(d); i_s++) {
			if (lb_z[i_s] > -maxdouble()) lb_u[i_s] = lb_z[i_s] / d[i_s]
			if (ub_z[i_s] <  maxdouble()) ub_u[i_s] = ub_z[i_s] / d[i_s]
		}
		// A_k: A·Z·D with the singular values below the cutoff set to zero
		AZd  = AZ :* d'
		if (rows(AZd) & cols(AZd)) {
			this.svd_(AZd, U, sv, Vt)
			if (hasmissing(sv)) {
				errprintf("Pseudoinverse estimate zhat failed: SVD did not "   +
				          "converge.\n")
				exit(504)
			}
		} else {
			U = J(rows(AZd),0,0); sv = J(0,1,0); Vt = J(0,cols(AZd),0)
		}
		cut  = (this.rcond == 0 ? sqrt(max((rows(this.A), cols(this.A)))      *
		                               epsilon(1))
		     : (this.rcond == -1 ? this.tolerance : this.rcond))
		keep = sv :> cut * max((sv \ 0))
		U_k  = U[., selectindex(keep)]
		V_k  = Vt[selectindex(keep), .]'
		A_k  = all(keep) ? AZd : (U_k :* sv[selectindex(keep)]') * V_k'
		this.rank         = sum(keep)
		this.sv_discarded = select(sv, ! keep)
		u0         = this.in_Z(this.Z, V_k * ((U_k' * this.b)                 :/
		                                      sv[selectindex(keep)]))
		if (! this.rank) u0 = J(cols(this.A),1,0)
		this.zhat0 = d :* u0
		// bounded least squares on A_k (BVLS); the bound tolerance
		// tol_b = tolerance·s_z, s_z = max|b| / max|A·Z| (1 if b = 0), is in
		// the units of z (divided by d for u) and has no floor of 1, so that
		// a table in units of 1e-9 is fitted as in units of 1
		a_max = rows(AZ) & cols(AZ) ? max(abs(AZ)) : 0
		s_z   = max((abs(this.b) \ 0)) / (a_max > 0 ? a_max : 1)
		if (s_z >= . | s_z <= 0) s_z = 1
		if (bounded) {
			free  = diagonal(this.Z) :> 0.5
			tol_b = this.tolerance * s_z :/ d
			this.bvls(A_k, this.b, lb_u, ub_u, free, this.tolerance,
			          this.iteration_limit, U_k, tol_b, u_hat, fix, fat,
			          this.step1, this.kkt_error)
		} else {
			u_hat = u0
			fix   = J(cols(this.A),1,0)
			fat   = J(cols(this.A),1,0)
			this.step1     = "converged"
			this.kkt_error = max((abs(A_k' * (A_k * u_hat - this.b)) \ 0))
		}
		this.zhat  = this.clip(this.in_Z(this.Z, d :* u_hat), lb_z, ub_z)
		this.nrmse = this.nrmse_(this.b - this.A * this.zhat, this.b)
		// break on convergence (NRMSE missing in both steps if sd(b) = 0)
		this.r     = n_iter
		if (n_iter > 1) {
			if (this.nrmse == nrmse_prev                                       |
			    abs(this.nrmse - nrmse_prev) < this.tolerance                  |
			    n_iter > this.iteration_limit) break
		}
	}
	this.fixed    = fix
	this.fixed_at = fat
	this.n_fixed  = sum(fix)
	if (hasmissing(this.zhat)) {
		this.zhat = J(cols(this.A),1,.)
		errprintf("Pseudoinverse estimate zhat failed.\n")
		exit(504)
	}

	// (z) Final solution (if available), or set this.z = this.zhat
	if (final < .) this.final = final
	this.alpha = 1                                     // Ridge (ℓ₂)
	w          = J(rows(this.A),1,0)
	if (this.final) {
		// (bounded) least-squares fitted vector (w) and its residual (rho)
		w               = A_k * u_hat                  // A_k·u0 if unbounded
		this.rho_source = bounded ? "bvls" : "pinv"
		this.rho        = norm(this.b - w)
		n_b    = norm(this.b)
		f_eq   = max((n_b, norm(abs(A_k) * abs(u_hat))))  // scale of the terms
		f_b    = f_eq > 0 ? min((max((1, n_b)), f_eq)) : max((1, n_b))
		// scale of the unknowns u: ‖u_hat‖_∞ (else ‖u0‖_∞, else 1)
		s_u    = max((abs(u_hat) \ 0))
		if (! (s_u > 0 & s_u < .)) s_u = max((abs(u0) \ 0))
		if (! (s_u > 0 & s_u < .)) s_u = 1
		// objective of zhat, which is feasible: z must not be worse
		d_u    = this.clip(u_hat, lb_u, ub_u) - u0
		f_hat  = d_u' * d_u
		f_tol  = sqrt(this.tolerance)                                          *
		         max((f_hat, this.tolerance * (s_u + s_u^2)))
		this.tol_v = sqrt(this.tolerance) * s_u        // bounds (in u)
		tol_a  = this.tolerance       * s_u
		tol_ve = sqrt(this.tolerance) * f_b            // ‖A_k·z − w*‖₂ (in b)
		tol_ae = this.tolerance       * f_b
		// anchor: u0 (clipped to the bounds) is the minimizer if it is
		// feasible within tolerance·s_u (bounds, V_k'·u) and tolerance·f
		u_c    = this.clip(u0, lb_u, ub_u)
		e_b    = max((lb_u - u0 \ u0 - ub_u \ 0))
		e_w    = max((norm(A_k * u0 - w), norm(A_k * u_c - w)))
		e_s    = this.rank ? norm(V_k' * (u_c - u_hat)) : 0
		reason = ""
		this.retry  = ""
		this.polish = "n/a"
		if (e_w <= tol_ae & e_b <= tol_a & e_s <= tol_a) {
			z_fin       = u_c
			this.solver = "none (anchor feasible)"
		} else {
			// otherwise, the exact minimizer by the dual semismooth Newton
			// method on V_k'·u = V_k'·u_hat (equivalent to A_k·u = w*)
			this.solver = "dual Newton (Mata)"
			ok = this.step2(V_k', V_k' * u_hat, u0, lb_u, ub_u, s_u, u_hat,
			                z_fin, reason)
			if (ok) {
				e_b    = max((lb_u - z_fin \ z_fin - ub_u \ 0))
				z_fin  = this.in_Z(this.Z, this.clip(z_fin, lb_u, ub_u))
				e_w    = norm(A_k * z_fin - w)
				e_s    = this.rank ? norm(V_k' * (z_fin - u_hat)) : 0
				d_u    = z_fin - u0
				f_fin  = d_u' * d_u                    // not worse than zhat
				if (! (e_w <= tol_ve & e_b <= this.tol_v))
					reason = "verification failed: ‖A_k·z - w*‖₂ = "           +
					         this.fmt(e_w) + " (tol " + this.fmt(tol_ve)       +
					         "), bound violation = " + this.fmt(e_b)           +
					         ", tol_v = " + this.fmt(this.tol_v)
				else if (e_s > this.tol_v)
					reason = "verification failed: ‖A_k⁺·(A_k·z - w*)‖₂ = "    +
					         this.fmt(e_s) + " > tol_v = "                   +
					         this.fmt(this.tol_v)
				else if (f_fin > f_hat + f_tol)
					reason = "objective " + this.fmt(f_fin) + " exceeds that " +
					         "of zhat, " + this.fmt(f_hat)
			}
		}
		if (reason == "") {
			this.z            = this.clip(this.in_Z(this.Z, d :* z_fin), lb_z,
			                              ub_z)
			this.final_status = "optimal"
			this.nrmse        = this.nrmse_(this.b - this.A * this.z, this.b)
		} else {
			this.warn("Step 2 failed (" + reason + "); falling back to zhat")
			this.z            = this.zhat
			this.final_status = "fallback: " + reason
		}
		this.eq_error = norm(A_k * (this.z :/ d) - w)
	} else {
		this.z            = this.zhat
		this.rho          = .
		this.rho_source   = "skipped"
		this.final_status = "skipped"
		this.solver       = ""
		this.retry        = ""
		this.polish       = ""
		this.tol_v        = .
		this.eq_error     = .
	}
	this.residual    = norm(this.b - this.A * this.z)
	this.bound_error = max((lb_z - this.z \ this.z - ub_z \ 0))

	// (x), (y) Variable and slack components of z
	this.x = colshape(this.z[1::n_x], this.p < . ? this.p : 1)
	this.y = (rows(this.z) > n_x ? this.z[|n_x+1\.|] : J(0,1,0))

	// (kappaC), (kappaB), (kappaA) Condition numbers
	C_canon     = k ? this.A[1::k, .] : J(0, cols(this.A), 0)
	this.kappaC = this.cond(C_canon,                          "e",
	                        cond_tolerance)
	this.kappaB = this.cond(this.A * this.pinv_(C_canon),     "e",
	                        cond_tolerance)
	this.kappaA = this.cond(this.A,                           "e",
	                        cond_tolerance)

	// (r2_partial), (nrmse_partial) M-block-based statistics
	this.r2_partial    = .                             // no M rows
	this.nrmse_partial = .
	if (rows(this.A) > k) {
		M_blk              = this.A[|k+1,1\.,n_x|]
		b_M                = this.b[|k+1\.|]
		res                = b_M - M_blk * this.z[1::n_x]
		this.r2_partial    = this.r2_(res,    b_M)
		this.nrmse_partial = this.nrmse_(res, b_M)
	}

	// (z_lower), (z_upper) Condition-weighted sensitivity band
	n_b = norm(this.b)
	d_u = (n_b > 0 & this.kappaA < . ? abs(this.z) * (this.kappaA              *
	                                   norm(this.b - this.A * this.z) / n_b)
	                                 : J(rows(this.z),1,.)) // b = 0: unbounded
	this.z_lower = this.z - d_u
	this.z_upper = this.z + d_u

	// (x_lower), (x_upper), (y_lower), (y_upper)
	this.x_lower = colshape(this.z_lower[1::n_x], this.p < . ? this.p : 1)
	this.x_upper = colshape(this.z_upper[1::n_x], this.p < . ? this.p : 1)
	this.y_lower = (rows(this.z) > n_x ? this.z_lower[|n_x+1\.|] : J(0,1,0))
	this.y_upper = (rows(this.z) > n_x ? this.z_upper[|n_x+1\.|] : J(0,1,0))
}

`TM' CLSPL2::corr(|`RS' reset, `RS' threshold)                     /* public  */
{
	/*

		(transmorphic matrix) corr()

		Compute the structural correlogram of the CLSP constraint system.

		This method deletes each row of the canonical constraint matrix
		C_canon = [C, S, 0] in turn and refits the model with the fitted
		settings (final, r, rcond, Z, tolerance, iteration_limit,
		cond_tolerance, bounds, slack_sign, scale), i.e. k refits for k
		constraint rows. It reports the row-wise RMSA together with the
		changes of the condition numbers, of the NRMSE and of the norms of
		zhat, z and x. Refits whose Step 1 did not converge or whose Step 2
		fell back to zhat are counted and reported by one summary note.

		Parameters:
		----
		reset : real scalar, default = 0
		    If 1, forces recomputation of all diagnostic values.

		threshold : real scalar, default = 0
		    If positive, limits the output to constraints with
		    RMSA_i ≥ threshold.

		Returns
		----
		associative array with the keys "constraint" (1-based), "rmsa_i",
		"rmsa_dkappaC", "rmsa_dkappaB", "rmsa_dkappaA", "rmsa_dnrmse",
		"rmsa_dzhat", "rmsa_dz", "rmsa_dx", "rmsa" and "failures"
	*/
	`RS' k, p, i_r, j_r, rc
	`RV' norms, idx
	`RM' C_canon
	`SS' fail, reasons
	`CC' CLSPL2           scalar obj
	`CC' AssociativeArray scalar dict, seen
	reset     = reset     < 1 | reset     >= . ? 0 : 1
	threshold = threshold < .                  ? threshold : 0
	if (rows(this.z) == 0) {
		errprintf("corr() requires a fitted model.\n")
		exit(301)
	}
	k       = this.C_idx[1]
	p       = this.C_idx[2]
	C_canon = k ? this.A[1::k, .] : J(0, cols(this.A), 0)
	norms   = sqrt(rowsum(C_canon:^2))

	// (RMSA) Total RMSA
	if (this.rmsa >= . | reset) {
		rc = 0
		for (i_r = 1; i_r <= k - 1; i_r++) {
			for (j_r = i_r + 1; j_r <= k; j_r++) {
				rc = rc + ((C_canon[i_r,.] * C_canon[j_r,.]')                  /
				           (norms[i_r] * norms[j_r]))^2
			}
		}
		this.rmsa = k < 2 ? . : sqrt(2 / k / (k - 1) * rc)
	}

	// (RMSA) Constraint-wise RMSA, changes in condition numbers and GoF
	if (rows(this.rmsa_i) != k | cols(this.rmsa_i) != 1 | reset) {
		this.rmsa_i       = J(k,1,.); this.rmsa_dkappaC = J(k,1,.)
		this.rmsa_dkappaB = J(k,1,.); this.rmsa_dkappaA = J(k,1,.)
		this.rmsa_dnrmse  = J(k,1,.); this.rmsa_dzhat   = J(k,1,.)
		this.rmsa_dz      = J(k,1,.); this.rmsa_dx      = J(k,1,.)
		this.rmsa_failures = 0
		seen    = AssociativeArray()
		for (i_r = 1; i_r <= k; i_r++) {
			obj        = CLSPL2()
			obj.A_base = select(this.A_base, (1::rows(this.A_base)) :!= i_r)
			obj.b      = select(this.b,      (1::rows(this.b))      :!= i_r)
			if (rows(obj.b) == 0) {                    // no rows left: 0 x n
				obj.A_base = J(0, cols(this.A_base), 0)
				obj.b      = J(0, 1, 0)
			}
			obj.C_idx  = k - 1, p
			this.refit(obj, obj.b)
			fail       = this.refit_failure(obj)
			if (fail != "") {
				this.rmsa_failures = this.rmsa_failures + 1
				seen.put(fail, 1)
			}
			rc = 0
			for (j_r = 1; j_r <= k; j_r++) {
				if (j_r != i_r) rc = rc + ((C_canon[i_r,.] * C_canon[j_r,.]')  /
				                           (norms[i_r] * norms[j_r]))^2
			}
			this.rmsa_i[i_r]       = k < 2 ? . : sqrt(1 / (k - 1) * rc)
			this.rmsa_dkappaC[i_r] = obj.kappaC - this.kappaC
			this.rmsa_dkappaB[i_r] = obj.kappaB - this.kappaB
			this.rmsa_dkappaA[i_r] = obj.kappaA - this.kappaA
			this.rmsa_dnrmse[i_r]  = obj.nrmse  - this.nrmse
			this.rmsa_dzhat[i_r]   = norm(obj.zhat) - norm(this.zhat)
			this.rmsa_dz[i_r]      = norm(obj.z)    - norm(this.z)
			this.rmsa_dx[i_r]      = this.fnorm(obj.x) - this.fnorm(this.x)
		}
		if (this.rmsa_failures) {
			reasons = invtokens(sort(seen.keys(), 1)', "; ")
			this.warn("corr(): " + strofreal(this.rmsa_failures) + " of "      +
			          strofreal(k) + " refits failed (" + reasons + ")")
		}
	}

	// Return the correlogram
	idx  = (k ? selectindex(this.rmsa_i :>= threshold :& this.rmsa_i :< .)
	          : J(0, 1, .))                            // NaN: not listed
	dict = AssociativeArray()
	dict.put("constraint",   idx)                      // 1-based indexing
	dict.put("rmsa_i",       this.rmsa_i[idx])
	dict.put("rmsa_dkappaC", this.rmsa_dkappaC[idx])
	dict.put("rmsa_dkappaB", this.rmsa_dkappaB[idx])
	dict.put("rmsa_dkappaA", this.rmsa_dkappaA[idx])
	dict.put("rmsa_dnrmse",  this.rmsa_dnrmse[idx])
	dict.put("rmsa_dzhat",   this.rmsa_dzhat[idx])
	dict.put("rmsa_dz",      this.rmsa_dz[idx])
	dict.put("rmsa_dx",      this.rmsa_dx[idx])
	dict.put("rmsa",         this.rmsa)
	dict.put("failures",     this.rmsa_failures)
	return(dict)
}

`TM' CLSPL2::ttest(|`RS' reset,        `RS' sample_size, `RS' seed,
					`SS' distribution, `RS' partial,
					`RS' simulate)                                 /* public  */
{
	/*

		(transmorphic matrix) ttest()

		Perform bootstrap or Monte Carlo t-tests on the NRMSE statistic from the
		CLSP estimator.

		The bootstrap (default) resamples the fitted residuals with replacement
		(A·z − b, or b_M − M·x with partial = 1); their expected sum of squares
		equals the observed one, so the null mean is close to the observed
		NRMSE by construction. The simulation (simulate = 1) replaces b (or
		only b_M) by draws from the standard normal, uniform or Laplace
		distribution and re-estimates the model with the fitted settings; it
		tests whether the observed NRMSE equals the mean NRMSE obtained when
		the right-hand side is pure noise. Failed refits are counted and
		reported by one summary note.

		Parameters:
		----
		reset : real scalar, default = 0
		    If 1, forces recomputation of the NRMSE null distribution (it is
		    otherwise reused only for the same settings).

		sample_size : real scalar, default = 50
		    Size of the sample under H₀ (a whole number ≥ 2).

		seed : real scalar
		    Optional random seed to override the default.

		distribution : string scalar
		    "normal" (default), "uniform" or "laplace".

		partial, simulate : real scalar, default = 0
		    t-test on the NRMSE of the M rows; Monte Carlo instead of bootstrap.

		Returns
		----
		associative array with the keys "p_one_left", "p_one_right",
		"p_two_sided", "nrmse", "mean_null", "std_null" and "failures"
		(missing p-values, with a note, if an NRMSE is missing or the null
		sample has zero variance)
	*/
	`RS' i_s, k, n, mean_null, std_null, t_stat, p_left, p_right, p_two, nrm,
	     finite, n_s
	`RV' residuals, bb, rows_M
	`SS' key, fail, reasons
	`CC' CLSPL2           scalar obj
	`CC' AssociativeArray scalar dict, seen
	reset       = reset    < 1 | reset    >= . ? 0  : 1
	partial     = partial  < 1 | partial  >= . ? 0  : 1
	simulate    = simulate < 1 | simulate >= . ? 0  : 1
	sample_size = sample_size >= . ? 50 : sample_size
	if (sample_size < 2 | sample_size != trunc(sample_size)) {
		errprintf("sample_size must be an integer ≥ 2, got "                   +
		          strofreal(sample_size) + ".\n")
		exit(198)
	}
	if (rows(this.z) == 0) {
		errprintf("ttest() requires a fitted model.\n")
		exit(301)
	}

	// Set the seed and distribution
	if (seed < .) {
		if (seed < 0 | seed != trunc(seed)) {
			errprintf("seed must be None or a non-negative integer, got "      +
			          strofreal(seed) + ".\n")
			exit(198)
		}
		this.seed = seed
	}
	if (strtrim(distribution) != "") this.distribution = strlower(strtrim(
	                                                     distribution))
	if (! anyof(("normal", "uniform", "laplace"), this.distribution)) {
		errprintf("Unsupported distribution: " + this.distribution + ".\n")
		exit(198)
	}
	k = this.C_idx[1]
	n = this.C_idx[2]
	if (partial & rows(this.A) == k) {
		this.warn("No M-block present in A; falling back to full NRMSE "       +
		          "t-test.")
		partial = 0
	}
	key = strofreal(sample_size) + "|" + strofreal(this.seed) + "|"            +
	      this.distribution + "|" + strofreal(partial) + "|"                   +
	      strofreal(simulate)

	// (t-test) Bootstrap-resampled or simulated NRMSE distribution under H0
	if (rows(this.nrmse_ttest) != sample_size | this.nrmse_ttest_key != key   |
	    reset) {
		rseed(this.seed)
		rows_M = rows(this.b) > k ? (k+1::rows(this.b)) : J(0,1,.)
		this.nrmse_ttest          = J(sample_size,1,.)
		this.nrmse_ttest_failures = 0
		seen                      = AssociativeArray()
		// (re)generate a nonparametric bootstrap sample
		if (! simulate) {
			residuals = (! partial ? this.A * this.z - this.b
			          : this.b[rows_M] - this.A[rows_M, 1..n] * this.z[1::n])
			bb        = ! partial ? this.b : this.b[rows_M]
			for (i_s = 1; i_s <= sample_size; i_s++) {
				this.nrmse_ttest[i_s] = this.nrmse_(residuals[
				                        runiformint(rows(residuals), 1, 1,
				                                    rows(residuals))], bb)
			}
		// (re)generate a parametric Monte Carlo sample
		} else {
			for (i_s = 1; i_s <= sample_size; i_s++) {
				obj        = CLSPL2()
				obj.A_base = this.A_base
				obj.C_idx  = this.C_idx
				if (! partial) {
					n_s = rows(this.b)
					bb  = (this.distribution == "normal"  ? this.rnorm_(n_s)
					    : (this.distribution == "uniform" ? this.runif_(n_s)
					    :                                   this.rlapl_(n_s)))
				} else {                               // simulate b_M only
					n_s = rows(rows_M)
					bb  = (k ? this.b[1::k] : J(0, 1, .))                    \
					      (this.distribution == "normal"  ? this.rnorm_(n_s)
					    : (this.distribution == "uniform" ? this.runif_(n_s)
					    :                                   this.rlapl_(n_s)))
				}
				obj.b = bb
				this.refit(obj, bb)
				this.nrmse_ttest[i_s] = (! partial ? obj.nrmse
				                                   : obj.nrmse_partial)
				fail  = this.refit_failure(obj)
				if (fail != "") {
					this.nrmse_ttest_failures = this.nrmse_ttest_failures + 1
					seen.put(fail, 1)
				}
			}
			if (this.nrmse_ttest_failures) {
				reasons = invtokens(sort(seen.keys(), 1)', "; ")
				this.warn("ttest(): " + strofreal(this.nrmse_ttest_failures) +
				          " of " + strofreal(sample_size)                     +
				          " refits failed (" + reasons + ")")
			}
		}
		this.nrmse_ttest_key = key
	}

	// Return the t-test (missing p-values if undefined)
	nrm       = ! partial ? this.nrmse : this.nrmse_partial
	finite    = ! hasmissing(this.nrmse_ttest)
	mean_null = finite ? mean(this.nrmse_ttest)            : .
	std_null  = finite ? sqrt(variance(this.nrmse_ttest))  : .
	if (! (finite & nrm < .)) {
		this.warn("The NRMSE is not finite (sd(b) = 0); p-values are "         +
		          "undefined (nan).")
		p_left = p_right = p_two = .
	} else if (std_null > 0) {
		t_stat  = (nrm - mean_null) / (std_null / sqrt(sample_size))
		p_left  = ttail(sample_size - 1, -t_stat)
		p_right = 1 - p_left
		p_two   = 2 * ttail(sample_size - 1, abs(t_stat))
	} else {
		this.warn("The null NRMSE sample has zero variance; p-values are "     +
		          "undefined (nan).")
		p_left = p_right = p_two = .
	}
	dict = AssociativeArray()
	dict.put("p_one_left",  p_left)
	dict.put("p_one_right", p_right)
	dict.put("p_two_sided", p_two)
	dict.put("nrmse",       nrm)
	dict.put("mean_null",   mean_null)
	dict.put("std_null",    std_null)
	dict.put("failures",    this.nrmse_ttest_failures)
	return(dict)
}

`SS' CLSPL2::x_bounds()                                            /* public  */
{
	/*
		--
		s = `SS' x_bounds()
		                      -  -
		bounds on x for the summary: "none", "[lo, hi]" or the ranges of lo, hi

		returns: (s)                                                     (1 x 1)
	*/
	`RV' lo, hi
	if (! rows(this.x_lb)) return("none")
	lo = this.x_lb; hi = this.x_ub
	if (all(lo :<= -maxdouble()) & all(hi :>= maxdouble())) return("none")
	if (all(lo :== lo[1]) & all(hi :== hi[1]))
		return("[" + this.fmt(lo[1], 1) + ", " + this.fmt(hi[1], 1) + "]")
	return("lb∈[" + this.fmt(min(lo), 1) + ", " + this.fmt(max(lo), 1)        +
	       "], ub∈[" + this.fmt(min(hi), 1) + ", " + this.fmt(max(hi), 1) + "]")
}

`SS' CLSPL2::inverse()                                             /* public  */
{
	/*
		--
		s = `SS' inverse()
		                      -  -
		type of the generalized inverse of Step 1

		returns: ("Moore-Penrose" or "Bott-Duffin")                      (1 x 1)
	*/
	if (rows(this.Z) == 0) return("Moore-Penrose")
	return(max(abs(this.Z - I(rows(this.Z)))) > this.tolerance
	       ? "Bott-Duffin" : "Moore-Penrose")
}

`VV' CLSPL2::bvls(`RM' A, `RV' b, `RV' lb, `RV' ub, `RV' free, `RS' tolerance,
				  `RS' iteration_limit, `RM' U, `RV' tol_b, `RV' z,
				  `TM' fixed, `TM' fixed_at, `SS' status, `RS' e_z)
				                                                   /* private */
{
	/*
		--
		bvls(A, b, lb, ub, free, tol, limit, U, tol_b, z, fixed, fixed_at, ...)
		                      -  -
		min ‖b − A·z‖₂ s.t. lb ≤ z ≤ ub (bounded-variable least squares,
		Lawson–Hanson / Stark–Parker) on the variables with free = 1 (the
		others stay at 0). The least-squares steps are solved in the basis U
		of the range of A, and the result is verified by the KKT conditions of
		the gradient per unit length of each column (relative to the longest
		one) within tol_g = tolerance·min(max(1, ‖A'·b‖_∞), ‖A‖_F·‖b‖₂)
		(‖A‖_F² if b = 0).
		Beyond iteration_limit passes, the active set is continued for up to
		10·n more passes; if it converges, the status is "bvls fallback" (with
		a note). A cycle, a failed KKT check or the last pass keep the last
		feasible estimate with a note (pyclsp and rclsp fall back to a
		solver-based BVLS).

		returns: z, fixed, fixed_at, status and the KKT error e_z
	*/
	`RS' n, s_g, tol_g, n_pass, t_min, k_rel, broke, idx_j, mx, v
	`RV' var, F, zs, lo, hi, t, hit, g, kkt, c_n, c_w, iF, iN, rhs
	`SS' key, reason
	`CC' AssociativeArray scalar visited
	n        = cols(A)
	var      = free :& (lb :< ub)                      // movable components
	F        = var :& ((lb :<= -maxdouble()) :| (ub :>= maxdouble())         :|
	                   ((lb :< 0) :& (ub :> 0)))       // free set
	z        = free :* this.clip(J(n,1,0), lb, ub)
	fixed_at = (free :& ! F)
	for (idx_j = 1; idx_j <= n; idx_j++) {             // feasible start
		if (var[idx_j] & ! F[idx_j])
			z[idx_j] = abs(lb[idx_j]) <= abs(ub[idx_j]) ? lb[idx_j] : ub[idx_j]
	}
	s_g      = any(b :!= 0) ? this.fnorm(A) * norm(b) : this.fnorm(A)^2
	tol_g    = tolerance * min((max((1, max((abs(A' * b) \ 0)))), s_g))
	c_n      = sqrt(colsum(A:^2))'                     // column lengths: the
	mx       = max((c_n \ 2.2250738585072014e-308))    // gradient per unit
	c_w      = (c_n :> 0) :* (c_n / mx) + (c_n :<= 0)  // length of column j
	visited  = AssociativeArray()
	reason   = "iteration_limit"
	broke    = 0
	k_rel    = .
	for (n_pass = 1; n_pass <= max((1, iteration_limit)) + 10 * n; n_pass++) {
		// beyond iteration_limit: the active set is continued (the
		// counterpart of the solver-based BVLS fallback of pyclsp)
		// least-squares step on F, up to the first blocking bound
		while (any(F)) {
			zs   = z
			// length(), not rows(): selectindex() of a 1 x 1 vector is 1 x 0
			iF   = selectindex(F)
			iN   = selectindex(! F)
			rhs  = length(iN) ? b - A[., iN] * z[iN] : b
			zs[iF] = this.pinv_(U' * A[., iF]) * (U' * rhs)
			lo   = F :& (zs :< lb - tol_b)
			hi   = F :& (zs :> ub + tol_b)
			if (! any(lo :| hi)) {
				z[iF] = this.clip(zs[iF], lb[iF], ub[iF])
				break
			}
			t    = J(n,1,.)                            // . = +∞
			for (idx_j = 1; idx_j <= n; idx_j++) {
				if (lo[idx_j]) t[idx_j] = (lb[idx_j] - z[idx_j])               /
				                          (zs[idx_j] - z[idx_j])
				if (hi[idx_j]) t[idx_j] = (ub[idx_j] - z[idx_j])               /
				                          (zs[idx_j] - z[idx_j])
			}
			t_min = max((0, min(t)))
			hit   = t :<= t_min + tolerance            // blocking bounds
			z[iF] = this.clip(z[iF] + t_min * (zs[iF] - z[iF]), lb[iF], ub[iF])
			for (idx_j = 1; idx_j <= n; idx_j++) {
				if (hit[idx_j] & lo[idx_j]) z[idx_j] = lb[idx_j]
				if (hit[idx_j] & hi[idx_j]) z[idx_j] = ub[idx_j]
				if (hit[idx_j]) {
					F[idx_j]        = 0
					fixed_at[idx_j] = n_pass
				}
			}
		}
		// KKT conditions, else release the largest violation
		g   = (A' * (A * z - b)) :/ c_w
		kkt = J(n,1,-maxdouble())
		for (idx_j = 1; idx_j <= n; idx_j++) {
			if (var[idx_j] & ! F[idx_j] & z[idx_j] == lb[idx_j])
				kkt[idx_j] = -g[idx_j] - tol_g
			else if (var[idx_j] & ! F[idx_j] & z[idx_j] == ub[idx_j])
				kkt[idx_j] =  g[idx_j] - tol_g
		}
		if (! any(kkt :> 0)) {
			e_z = 0
			for (idx_j = 1; idx_j <= n; idx_j++) {     // full KKT check
				if (! var[idx_j]) continue
				v   = (z[idx_j] <= lb[idx_j] ? -g[idx_j]
				    : (z[idx_j] >= ub[idx_j] ? g[idx_j] : abs(g[idx_j])))
				e_z = max((e_z, v))
			}
			if (e_z <= tol_g) {
				fixed  = free :& ! F
				status = "converged"
				if (n_pass > max((1, iteration_limit))) {
					this.warn("Bounded least-squares active set did not "      +
					          "converge (iteration_limit); the active set "    +
					          "was continued (" + strofreal(n_pass)            +
					          " passes)")
					status = "bvls fallback"
				}
				return
			}
			reason = "KKT error " + this.fmt(e_z) + " > tol_g = "            +
			         this.fmt(tol_g)
			broke  = 1
			break
		}
		k_rel           = selectindex(kkt :== max(kkt))[1]
		F[k_rel]        = 1
		fixed_at[k_rel] = 0
		key = invtokens(strofreal(F')) + "," +
		      invtokens(strofreal((z :* ! F)', "%21x"))
		if (visited.exists(key)) {
			reason          = "cycle"
			F[k_rel]        = 0                        // last feasible point
			fixed_at[k_rel] = n_pass
			broke           = 1
			break
		}
		visited.put(key, 1)
	}
	if (! broke & k_rel < .) {
		F[k_rel]        = 0                            // last feasible point
		fixed_at[k_rel] = n_pass
	}
	g   = (A' * (A * z - b)) :/ c_w
	e_z = 0
	for (idx_j = 1; idx_j <= n; idx_j++) {
		if (! var[idx_j]) continue
		v   = (z[idx_j] <= lb[idx_j] ? -g[idx_j]
		    : (z[idx_j] >= ub[idx_j] ? g[idx_j] : abs(g[idx_j])))
		e_z = max((e_z, v))
	}
	this.warn("Bounded least-squares active set did not converge (" + reason  +
	          "); the last feasible estimate is kept")
	fixed  = free :& ! F
	status = "not converged: " + reason
}

`RS' CLSPL2::step2(`RM' B, `RV' c, `RV' u0, `RV' lb, `RV' ub, `RS' s_u,
				   `RV' u_r, `RV' u, `SS' reason)                  /* private */
{
	/*
		--
		ok = `RS' step2(B, c, u0, lb, ub, s_u, u_r, u, reason)
		                      -  -
		min ‖u − u0‖₂² s.t. B·u = c, lb ≤ u ≤ ub, where B has orthonormal rows
		and u_r (here u_hat) is a feasible point with B·u_r = c. The program is
		solved exactly by a semismooth Newton method on its dual: for the
		multipliers λ, u(λ) = clip(u0 − B'·λ, lb, ub) satisfies the bounds,
		and the dual function is concave with the gradient F(λ) = B·u(λ) − c.
		The minimizer is unique, so F(λ) = 0 gives the solution.
		- Direction: the regularized Newton step (B_F·B_F' + μ·I)⁻¹·F on the
		  free set, μ = min(1, ‖F‖/s_0), s_0 = max(s_u, ‖u0‖_∞); a singular
		  B_F·B_F' (e.g. a solution on the bounds) still gives a direction,
		  and μ → 0 near the solution.
		- Step: the exact maximizer of the piecewise quadratic dual along the
		  direction (exact_step(); a flat segment is crossed to its
		  breakpoint), safeguarded by an Armijo backtracking and a gradient
		  step; a step that leaves λ unchanged is rejected.
		- Face solve: if λ stalls (when |u|, |u0| ≫ its own accuracy, rounding
		  can lose the digits of u), the program is solved in the primal on
		  the face of λ, anchored at u_r: u_F = u_r,F + B_F⁺·r +
		  N·N'·(u0_F − u_r,F), r = c − B·(u_A; u_r,F), N a basis of null(B_F);
		  the result is kept if ‖F‖ shrinks.
		- Exit: converged at ‖F‖ ≤ 1e-12·s_u; an exit at ‖F‖ ≤ 1e-6·s_u is
		  left to the verification of the caller. If |u0| exceeds |u| by
		  ~1/ε, binary64 separates neither the feasible points by ‖u − u0‖²
		  nor the signs of their KKT multipliers: the face solve is then
		  optimal on its face only.
		- A missing value in u0, c, u_r or B fails at once.

		returns: (1 if converged, else 0 with a reason)                  (1 x 1)
	*/
	`RS' it, t, t_min, g0, g1, slope, nF, nF1, tolF, s_0, newton, acc, mu, k
	`RV' lam, v, F, d, lam1, u1, F1, fr, iF, iA, L, r, s
	`RM' BF, H, X, Uf, Vt, N
	if (hasmissing(u0) | hasmissing(c) | hasmissing(u_r) | hasmissing(B)) {
		u      = u_r
		reason = "non-finite input (u0, c, u_r or B)"
		return(0)
	}
	lam  = J(rows(B),1,0)
	tolF = 1e-12 * s_u
	s_0  = max((s_u \ abs(u0)))
	if (rows(B) == 0) {                                // A_k = 0: u = clip(u0)
		u = this.clip(u0, lb, ub)
		return(1)
	}
	for (it = 1; it <= 1000; it++) {
		v  = u0 - B' * lam
		u  = this.clip(v, lb, ub)
		F  = B * u - c
		nF = norm(F)
		if (nF <= tolF) return(1)
		g0 = 0.5 * (u - u0)' * (u - u0) + lam' * F
		fr = (v :> lb) :& (v :< ub)                    // free coordinates
		iF = selectindex(fr)
		for (newton = 1; newton >= 0; newton--) {
			if (newton) {                              // regularized Newton
				mu = min((1, nF / s_0))                // (the eigenvalues of
				if (length(iF)) {                      // B_F·B_F' are ≤ 1: B
					BF = B[., iF]                      // has orthonormal rows)
					H  = BF * BF'
					symeigensystem(H, X, L)
					L  = L :* (L :> 0)
					d  = (X :/ (L :+ mu)) * (X' * F)
				} else d = F
			} else d = F                               // gradient ascent
			slope = F' * d
			t     = this.exact_step(v, B' * d, lb, ub, slope)
			if (! (t > 0 & t < maxdouble())) t = 1     // else a unit step
			t_min = 1e-10 * min((1, t))
			acc   = 0
			while (t >= t_min) {
				lam1 = lam + t * d
				if (lam1 == lam) break                 // below its rounding
				u1   = this.clip(u0 - B' * lam1, lb, ub)
				F1   = B * u1 - c
				nF1  = norm(F1)
				g1   = 0.5 * (u1 - u0)' * (u1 - u0) + lam1' * F1
				if (g1 < . & (g1 >= g0 + 1e-4 * min((1, t)) * slope          |
				    (g1 >= g0 - 1e-13 * max((1, abs(g0))) & nF1 < nF))) {
					acc = 1                            // Armijo ascent (or,
					break                              // a rounding guard, a
				}                                      // smaller ‖F‖ with g
				t    = t / 2                           // lower by no more
			}                                          // than its rounding)
			if (acc) break
		}
		if (! acc) break
		lam = lam1
	}
	v      = u0 - B' * lam
	u      = this.clip(v, lb, ub)
	F      = B * u - c
	fr     = (v :>= lb) :& (v :<= ub) :& (lb :< ub)    // free (closed)
	iF     = selectindex(fr)
	iA     = selectindex(! fr)
	if (norm(F) > tolF & length(iF)) {                 // primal, on the face
		BF = B[., iF]
		r  = c - BF * u_r[iF]
		if (length(iA)) r = r - B[., iA] * u[iA]
		fullsvd(BF, Uf, s, Vt)
		k  = sum(s :> max((rows(BF), cols(BF))) * epsilon(1) * max((s \ 0)))
		u1 = u
		u1[iF] = u_r[iF] + this.pinv_(BF) * r
		if (k < cols(BF)) {                            // null(B_F)
			N = Vt[(k + 1)::cols(BF), .]'
			u1[iF] = u1[iF] + N * (N' * (u0[iF] - u_r[iF]))
		}
		u1 = this.clip(u1, lb, ub)
		F1 = B * u1 - c
		if (norm(F1) < norm(F)) {
			u  = u1
			F  = F1
		}
	}
	if (norm(F) <= 1e-6 * s_u) return(1)               // verified by the caller
	reason = "dual Newton did not converge (‖B·u - c‖₂ = "                    +
	         this.fmt(norm(F)) + ")"
	return(0)
}

`RS' CLSPL2::exact_step(`RV' v, `RV' w, `RV' lb, `RV' ub, `RS' p)  /* private */
{
	/*
		--
		t = `RS' exact_step(v, w, lb, ub, p)
		                             -  -
		maximizer t > 0 of the concave φ(t) = g(λ + t·d), φ'(0) = p > 0, for
		the dual function g of step2(). With z(t) = v − t·w (w = B'·d),
		φ'(t) = p + w'·(clip(z(t)) − clip(v)) is continuous, nonincreasing and
		linear between the breakpoints (z_i at a finite lb_i < ub_i; a fixed
		lb_i = ub_i or an unbounded side, ±maxdouble(), has none). A bisection
		over the sorted breakpoints, with φ' evaluated exactly, finds the
		piece of the root; on it, φ'' = −Σ w_i² over the free i is computed
		exactly and the linear equation solved. t ≤ t_cap (larger breakpoints
		are dropped), and a numerically empty piece is stepped over.

		returns: (t, or . if none is found)                              (1 x 1)
	*/
	`RS' mw, t_cap, lo, hi, j, t0, t1, tm, p0, k, last
	`RV' u_c, il, iu, T, z
	if (! (p > 0 & p < .)) return(.)
	mw = max(abs(w))
	if (! (mw > 0 & mw < .)) return(.)
	t_cap = 1e300 / mw                                 // |t·w| ≤ 1e300
	if (! (t_cap < maxdouble())) t_cap = maxdouble()   // (an overflow)
	u_c   = this.clip(v, lb, ub)
	il    = selectindex((w :!= 0) :& (lb :< ub) :& (lb :> -maxdouble()))
	iu    = selectindex((w :!= 0) :& (lb :< ub) :& (ub :<  maxdouble()))
	T     = J(0,1,.)
	if (length(il)) T = T \ ((v[il] - lb[il]) :/ w[il])
	if (length(iu)) T = T \ ((v[iu] - ub[iu]) :/ w[iu])
	// the breakpoints in (0, t_cap] (an overflow is missing), sorted, ties
	// merged; the bisection keeps φ'(T[lo]) > 0 and φ'(T[hi]) ≤ 0
	if (rows(T)) T = select(T, (T :> 0) :& (T :<= t_cap))
	if (rows(T)) T = uniqrows(T)
	lo    = 0
	hi    = rows(T) + 1
	while (hi - lo > 1) {
		j = floor((lo + hi) / 2)
		if (p + w' * (this.clip(v - T[j] * w, lb, ub) - u_c) > 0) lo = j
		else                                                     hi = j
	}
	t0    = 0
	p0    = p
	if (lo > 0) {
		t0 = T[lo]
		p0 = p + w' * (this.clip(v - t0 * w, lb, ub) - u_c)
	}
	last  = (hi > rows(T))                             // the last piece
	if (! last) {
		t1 = T[hi]
		tm = (t0 + t1) / 2
	}
	else {
		t1 = t_cap
		tm = min((t0 + max((1, t0)), t_cap))
	}
	if (! (tm > t0 & tm < t1)) {                       // numerically empty
		if (! last) return(t1)
		return(.)
	}
	z     = v - tm * w
	k     = sum(((z :> lb) :& (z :< ub)) :* (w :^ 2))  // −φ'' on the piece
	if (k > 0)  return(min((t0 + p0 / k, t1)))
	if (! last) return(t1)
	return(.)
}

`VV' CLSPL2::refit(`CC' CLSPL2 scalar obj, `RV' b)                 /* private */
{
	/*
		--
		refit(obj, b)
		                      -  -
		refit obj (its A_base, C_idx and b) with the fitted settings of this

		returns: N/A, updates obj
	*/
	obj.S_idx   = this.S_idx
	obj.m       = this.m
	obj.p       = this.p
	obj.problem = this.problem
	obj.Z       = this.Z
	obj.quiet   = 1                                    // notes are summarized
	obj.solve("", J(0,0,.), J(0,0,.), J(0,0,.), b, ., ., ., ., .,
	          this.r_max, J(0,0,.), this.rcond, this.tolerance,
	          this.iteration_limit, this.final, this.cond_tolerance,
	          this.x_lb, this.x_ub,
	          this.slack_sign, this.scale)
}

`SS' CLSPL2::refit_failure(`CC' CLSPL2 scalar obj)                 /* private */
{
	/*
		--
		s = `SS' refit_failure(obj)
		                      -  -
		reason of a failed diagnostic refit ("" if it succeeded)

		returns: (s)                                                     (1 x 1)
	*/
	if (! anyof(("converged", "bvls fallback"), obj.step1))
	                                        return("step1: " + obj.step1)
	if (substr(obj.final_status, 1, 8) == "fallback")
	                                        return("final: " + obj.final_status)
	return("")
}

`RV' CLSPL2::clip(`RV' v, `RV' lb, `RV' ub)                        /* private */
{
	/*
		--
		v = `RV' clip(v, lb, ub)
		                      -  -
		elementwise min(max(v, lb), ub)

		returns: (v)                                                     (n x 1)
	*/
	if (! rows(v)) return(v)
	return(rowmin((rowmax((v, lb)), ub)))
}

`RV' CLSPL2::in_Z(`RM' Z, `RV' u)                                  /* private */
{
	/*
		--
		u = `RV' in_Z(Z, u)
		                      -  -
		project u onto the subspace of Z: the coordinates with Z_jj ≤ 0.5 of a
		diagonal (0/1) Z are set to exactly 0, else Z·u (A·Z·(Z·u) = A·Z·u)

		returns: (u)                                                     (n x 1)
	*/
	if (! any(Z - diag(diagonal(Z)))) return(u :* (diagonal(Z) :> 0.5))
	return(Z * u)
}

`RM' CLSPL2::pinv_(`RM' X)                                         /* private */
{
	/*
		--
		P = `RM' pinv_(X)
		                      -  -
		Moore–Penrose pseudoinverse with the cutoff of scipy.linalg.pinv,
		also of an empty matrix

		returns: (P)                                                     (n x m)
	*/
	`RV' s, keep
	`RM' U, Vt
	if (rows(X) == 0 | cols(X) == 0) return(J(cols(X), rows(X), 0))
	this.svd_(X, U, s, Vt)
	keep = s :> max((rows(X), cols(X))) * epsilon(1) * max((s \ 0))
	if (! any(keep)) return(J(cols(X), rows(X), 0))
	return((Vt[selectindex(keep), .]' :/ s[selectindex(keep)]')               *
	       U[., selectindex(keep)]')
}

`VV' CLSPL2::svd_(`RM' X, `RM' U, `RV' s, `RM' Vt)                 /* private */
{
	/*
		--
		svd_(X, U, s, Vt)
		                      -  -
		thin SVD X = U·diag(s)·Vt of any shape (Mata's svd() requires
		rows(X) ≥ cols(X): a wide X is factored as X')

		returns: U (m × k), s (k × 1), Vt (k × n), k = min(m, n)
	*/
	`RM' U2, Vt2
	if (rows(X) >= cols(X)) {
		svd(X, U, s, Vt)
		return
	}
	svd(X', U2, s, Vt2)                                // X' = U2·S·Vt2
	U  = Vt2'
	Vt = U2'
}

`RS' CLSPL2::whole(`RS' v, `SS' name)                              /* private */
{
	/*
		--
		v = `RS' whole(v, name)
		                      -  -
		a finite, positive whole number, else an error

		returns: (v)                                                     (1 x 1)
	*/
	if (v >= . | v < 1 | v != trunc(v)) {
		errprintf(name + " must be a positive whole number.\n")
		exit(198)
	}
	return(v)
}

`RS' CLSPL2::popsd(`RV' v)                                         /* private */
{
	/*
		--
		s = `RS' popsd(v)
		                      -  -
		population standard deviation

		returns: (s)                                                     (1 x 1)
	*/
	if (! rows(v)) return(.)
	return(sqrt(mean((v :- mean(v)):^2)))
}

`RS' CLSPL2::nrmse_(`RV' res, `RV' b)                              /* private */
{
	/*
		--
		nrmse = `RS' nrmse_(res, b)
		                      -  -
		NRMSE = ‖res‖₂ / sqrt(n) / sd(b) (missing, i.e. ∞, if sd(b) = 0)

		returns: (nrmse)                                                 (1 x 1)
	*/
	`RS' s
	s = this.popsd(b)
	return(s > 0 & s < . ? norm(res) / sqrt(rows(b)) / s : .)
}

`RS' CLSPL2::r2_(`RV' res, `RV' b)                                 /* private */
{
	/*
		--
		r2 = `RS' r2_(res, b)
		                      -  -
		R² = 1 − ‖res‖² / ‖b − mean(b)‖² (missing if sd(b) = 0)

		returns: (r2)                                                    (1 x 1)
	*/
	`RS' s
	s = this.popsd(b)
	return(s > 0 & s < . ? 1 - norm(res)^2 / norm(b :- mean(b))^2 : .)
}

`RS' CLSPL2::fnorm(`RM' X)                                         /* private */
{
	/*
		--
		n = `RS' fnorm(X)
		                      -  -
		Frobenius (Euclidean for vectors) norm

		returns: (n)                                                     (1 x 1)
	*/
	if (! rows(X) | ! cols(X)) return(0)
	return(sqrt(sum(X:^2)))
}

`RS' CLSPL2::allclose(`RM' a, `RM' b, `RS' atol, |`RS' rtol)      /* private */
{
	/*
		--
		ok = `RS' allclose(a, b, atol[, rtol])
		                      -  -
		numpy.allclose: |a − b| ≤ atol + rtol·|b| (rtol = 1e-5 by default)

		returns: (0 or 1)                                                (1 x 1)
	*/
	if (rtol >= .) rtol = 1e-5
	if (rows(a) != rows(b) | cols(a) != cols(b)) return(0)
	if (! rows(a) | ! cols(a))                   return(1)
	return(all(abs(a - b) :<= atol :+ rtol * abs(b)))
}

`RS' CLSPL2::cond(`RM' X, |`SS' n, `RS' tol)                       /* private */
{
	/*
		--
		c = `RS' cond(X[, n, tol])
		                      -  -
		condition number σ_max / σ_min over the singular values σ > tol·σ_max
		of X (tol = 1e-14 by default; n other than "e": the Frobenius-norm
		condition number over the same singular values)

		returns: (c)                                                     (1 x 1)
	*/
	`RS' smax
	`RV' s
	n    = n != "" ? strlower(substr(strtrim(n), 1, 1)) : "e"
	tol  = tol < . ? tol : 1e-14

	if (! rows(X) | ! cols(X))  return(.)
	s    = select((s= svdsv(X)), s :> tol * (smax=max(s)))
	if (! rows(s))              return(.)
	if (n ==  "e")              return(smax            / min(s)                )
	else                        return(sqrt(sum(s:^2)) * sqrt(sum((1 :/ s):^2)))
}

`SS' CLSPL2::fmt(`RS' x, | `RS' g)                                 /* private */
{
	/*
		--
		s = `SS' fmt(x)
		                      -  -
		x as "%.3e" (or as "%g" if g = 1, ±inf for an unbounded side)

		returns: (s)                                                     (1 x 1)
	*/
	if (x <= -maxdouble()) return("-inf")
	if (x >=  maxdouble()) return("inf")
	if (g == 1)            return(strtrim(strofreal(x, "%12.0g")))
	return(strtrim(strofreal(x, "%10.3e")))
}

`VV' CLSPL2::warn(`SS' msg)                                        /* private */
{
	/*
		--
		warn(msg)
		                      -  -
		display a note (the counterpart of a Python RuntimeWarning)

		returns: N/A
	*/
	if (! this.quiet) printf("{txt}note: %s\n", msg)
}

`RV' CLSPL2::rnorm_(`RS'  n)                                       /* private */
{
	/*
		--
		b = `RV' rnorm_(n)
		                      -  -
		standard normal pseudorandom variates

		returns: (X)                                                     (n x 1)
	*/
	return(rnormal(n, 1, 0, 1))
}

`RV' CLSPL2::runif_(`RS'  n)                                       /* private */
{
	/*
		--
		b = `RV' runif_(n)
		                      -  -
		uniform pseudorandom variates between −1 and 1

		returns: (X)                                                     (n x 1)
	*/
	return(runiform(n, 1, -1, 1))
}

`RV' CLSPL2::rlapl_(`RS'  n)                                       /* private */
{
	/*
		--
		b = `RV' rlapl_(n)
		                      -  -
		Laplace pseudorandom variates (location 0, scale 1)

		returns: (X)                                                     (n x 1)
	*/
	return(rlaplace(n, 1, 0, 1))
}

`SS' clspl2_version()                                              /* public  */
{
	/*
		--
		v = `SS' clspl2_version()
		                      -  -
		version of the library, checked by clspl2, tmpinvl2 and lppinvl2 when
		they load (an older lclspl2.mlib has another interface of CLSPL2)

		returns: "2.0.1"                                                 (1 x 1)
	*/
	return("2.0.1")
}
end

version 15.1: lmbuild lclspl2.mlib, replace size(48)
