% bvar.models.tvpvar_sv - posterior draws of a VAR with time-varying coefficients and stochastic
% volatility, under the Minnesota prior on the initial coefficients. The model is that of
% Primiceri (2005), with log-volatility innovations that are independent across equations.
% Written for this toolkit.
%
%   res = bvar.models.tvpvar_sv(Y0, Y, p)
%   res = bvar.models.tvpvar_sv(Y0, Y, p, 'lev', [3 4], 'kQ', .01, 'nsim', 5000, 'draws', true)
%
%   Y0 : presample, at least max(p, 4) rows, same columns as Y
%   Y  : T x n sample, n >= 2, T >= 5, no NaN or Inf
%   p  : lag length
%
%   'lev'    : the variables in levels, whose own first lag has prior mean one; default none
%   'c1'     : shrinkage of the own lags, default .2^2
%   'c2'     : shrinkage of the lags of the other variables, default .1^2
%   'c3'     : prior variance of the initial intercepts, default 100
%   'kQ'     : tightness of the drift of the coefficients, default .01
%   'kS'     : tightness of the drift of the free elements of L_t, default .01
%   'prior'  : struct with any of the fields of res.prior, which replace the defaults
%   'nsim'   : number of draws kept, default 20000
%   'burnin' : number of draws discarded first, default 5000
%   'seed'   : if given, rng(seed, 'twister') is set before the first draw
%   'draws'  : true also returns res.draws; default false
%   'tkeep'  : the periods whose states res.draws holds, default T
%
% The model is
%   y_t = X_t*beta_t + e_t,  e_t ~ N(0, Sig_t),  inv(Sig_t) = L_t'*diag(exp(-h_t))*L_t,
% with X_t = kron(I_n, x_t'), x_t = (1, y_{t-1}', ..., y_{t-p}')', beta_t = vec(A_t) for a k x n
% matrix A_t, k = 1 + n*p, and L_t unit lower triangular with the m = n*(n-1)/2 free elements
% l_t = (l_21, l_31, l_32, ...)'. The states are random walks from beta_0, l_0 and h_0: beta_t
% has innovation covariance matrix Q, l_t has S = blkdiag(S_1, ..., S_{n-1}), where S_j belongs
% to row j + 1 of L_t, and h_it has innovation variance sigh2_i.
%
% The prior, with s2 the residual variances of AR(4) fits (bvar.priors.resid_var_ar4), is
%   beta_0  ~ N(vec(B0), diag(V)), the Minnesota prior of bvar.models.var_inw
%   l_0     ~ N(0, diag(Vl)), with Vl = s2(i)/s2(j) for the element l_ij
%   h_0     ~ N(log(s2), 10*I)
%   Q       ~ IW(2*n*k, kQ^2*2*n*k*diag(Vq)), with Vq equal to V except that the intercept of
%             equation i has s2(i)
%   S_j     ~ IW(j + 1, kS^2*(j + 1)*diag(Vl_j)), with Vl_j the elements of Vl of row j + 1
%   sigh2_i ~ IG(3, .1)
% res.prior holds it in the fields beta0_mean (n*k x 1), beta0_var, l0_mean (m x 1), l0_var,
% h0_mean (n x 1), h0_var, Q_nu, Q_S0, S_nu (1 x n-1), S_S0 (cell of the n - 1 scale matrices),
% sigh2_nu and sigh2_S0 (n x 1 each).
%
%   res.s2       : n x 1 residual variances of the AR(4) fits
%   res.A_mean   : k x n x T posterior mean of A_t, intercept first
%   res.l_mean   : T x m posterior mean of l_t
%   res.h_mean   : T x n posterior mean of h_t
%   res.Sig_mean : T x n x n posterior mean of Sig_t
%   res.Q_mean, res.S_mean, res.sigh2_mean : posterior means of Q, S and sigh2
%   res.draws    : A (nsim x k*n x q, each row a k x n matrix A_t(:)'), l (nsim x m x q),
%                  h (nsim x n x q) and Sig (nsim x n x n x q) at the q periods of 'tkeep';
%                  Q (nsim x n*k x n*k), S (nsim x m x m) and sigh2 (nsim x n)
%   plus the settings: nsim, burnin, seed, p, tkeep
%
% The sampler follows Chan (2027), with the initial states beta_0 and l_0 integrated out of the
% draws of the paths. Each sweep draws
%   1. the path of beta_t given beta_1 ~ N(beta0_mean, beta0_var + Q), by the precision sampler
%      of Chan and Jeliazkov (2009);
%   2. the path of l_t given l_1 ~ N(l0_mean, l0_var + S), by the same sampler;
%   3. the path of h_it of each equation, by the auxiliary mixture sampler of Kim, Shephard and
%      Chib (1998) (bvar.sv.ksc_rw_h0);
%   4. beta_0 given beta_1, l_0 given l_1 and h_0 given h_1;
%   5. Q, S_1, ..., S_{n-1} and sigh2.
% Step 3 draws the mixture indicators immediately before each path, and the other steps do not
% condition on them. This is the order of Del Negro and Primiceri (2015). Steps 1 and 2
% consume T*(n*k + m) standard normals, and step 3 consumes T uniforms and T standard normals
% per equation. Step 4 consumes n*k + m + n standard normals, and step 5 makes n calls to
% iwishrnd and one call to gamrnd.
%
% Step 3 uses log(u^2 + 1e-4) of the orthogonalized errors u = L_t*e_t. Scale the data, to
% percent for example, so that u^2 is large relative to 1e-4. The coefficients are not restricted
% to the stationary region. The draws are serially dependent, so check them with bvar.diag before
% use. With the default 'tkeep', res.draws.A and res.draws.Sig have the layout of
% bvar.forecast.predictive.
%
% See:
% Primiceri, G.E. (2005). Time Varying Structural Vector Autoregressions and Monetary Policy,
% Review of Economic Studies, 72(3): 821-852.
% Del Negro, M. and Primiceri, G.E. (2015). Time Varying Structural Vector Autoregressions and
% Monetary Policy: A Corrigendum, Review of Economic Studies, 82(4): 1342-1345.
% Kim, S., Shephard, N. and Chib, S. (1998). Stochastic Volatility: Likelihood Inference and
% Comparison with ARCH Models, Review of Economic Studies, 65(3): 361-393.
% Chan, J.C.C. and Jeliazkov, I. (2009). Efficient Simulation and Integrated Likelihood
% Estimation in State Space Models, International Journal of Mathematical Modelling and
% Numerical Optimisation, 1(1/2): 101-120.
% Chan, J.C.C. (2027). Bayesian Macroeconometrics: Methods and Applications. Chapman &
% Hall/CRC.

function res = tvpvar_sv(Y0, Y, p, varargin)
lev = []; c1 = .2^2; c2 = .1^2; c3 = 100; kQ = .01; kS = .01; given = struct();
nsim = 20000; burnin = 5000; seed = []; keep_draws = false; tkeep = [];
iv = 1;
while iv <= numel(varargin)
    if iv == numel(varargin)
        error('bvar:models:tvpvar_sv:badOption', 'option ''%s'' has no value', ...
            char(string(varargin{iv})));
    end
    switch lower(char(string(varargin{iv})))
        case 'lev',    lev = varargin{iv+1};
        case 'c1',     c1 = varargin{iv+1};
        case 'c2',     c2 = varargin{iv+1};
        case 'c3',     c3 = varargin{iv+1};
        case 'kq',     kQ = varargin{iv+1};
        case 'ks',     kS = varargin{iv+1};
        case 'prior',  given = varargin{iv+1};
        case 'nsim',   nsim = varargin{iv+1};
        case 'burnin', burnin = varargin{iv+1};
        case 'seed',   seed = varargin{iv+1};
        case 'draws',  keep_draws = varargin{iv+1};
        case 'tkeep',  tkeep = varargin{iv+1};
        otherwise, error('bvar:models:tvpvar_sv:badOption', 'unknown option ''%s''', ...
                char(string(varargin{iv})));
    end
    iv = iv + 2;
end

[T, n] = size(Y);
if n < 2
    error('bvar:models:tvpvar_sv:badData', 'Y must have at least two columns (variables)');
end
if size(Y0, 2) ~= n
    error('bvar:models:tvpvar_sv:badData', 'Y0 has %d columns and Y has %d', size(Y0, 2), n);
end
if size(Y0, 1) < max(p, 4) || T < 5
    error('bvar:models:tvpvar_sv:badData', ['Y0 has %d rows and Y has %d; the lags and the ' ...
        'AR(4) fits need at least %d and 5'], size(Y0, 1), T, max(p, 4));
end
if ~all(isfinite([Y0(:); Y(:)]))
    error('bvar:models:tvpvar_sv:badData', 'Y0 and Y contain NaN or Inf');
end
ispos = @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0;
iscount = @(x, lo) isnumeric(x) && isscalar(x) && isfinite(x) && x >= lo && x == fix(x);
if ~all(ismember(lev, 1:n)) || ~ispos(c1) || ~ispos(c2) || ~ispos(c3) || ~ispos(kQ) ...
        || ~ispos(kS) || ~iscount(nsim, 1) || ~iscount(burnin, 0)
    error('bvar:models:tvpvar_sv:badOption', ['lev must index columns of Y, c1, c2, c3, kQ ' ...
        'and kS must be positive, nsim a positive integer and burnin a nonnegative integer']);
end
if isempty(tkeep), tkeep = T; end
if ~(isscalar(keep_draws) && (islogical(keep_draws) || isnumeric(keep_draws))) ...
        || ~(isnumeric(tkeep) && all(ismember(tkeep(:), 1:T)))
    error('bvar:models:tvpvar_sv:badOption', ...
        'draws must be true or false and tkeep must index rows of Y');
end
tkeep = tkeep(:)'; q = numel(tkeep);

[~, Z] = bvar.util.build_lags([Y0(end-p+1:end, :); Y], p);
k = size(Z, 2); nk = n*k; m = n*(n-1)/2;

% the default prior; Vq is V except that the intercept of equation i has s2(i)
s2 = bvar.priors.resid_var_ar4(Y0, Y);
[C, i1, i2] = bvar.priors.minnesota_C(n, p, s2);
[Vl, Vq] = bvar.priors.vtheta(i1, i2, [c1 c2 1 1], C, s2);
V = Vq; V(1:k:end) = c3;
B0 = zeros(k, n);
B0(sub2ind(size(B0), 1 + lev, lev)) = 1;
prior = struct('beta0_mean', B0(:), 'beta0_var', diag(V), 'l0_mean', zeros(m, 1), ...
    'l0_var', diag(Vl), 'h0_mean', log(s2), 'h0_var', 10*eye(n), 'Q_nu', 2*nk, ...
    'Q_S0', kQ^2*2*nk*diag(Vq), 'S_nu', (1:n-1) + 1, 'S_S0', {cell(1, n-1)}, ...
    'sigh2_nu', 3*ones(n, 1), 'sigh2_S0', .1*ones(n, 1));
off = 0;
for j = 1:n-1
    prior.S_S0{j} = kS^2*(j + 1)*diag(Vl(off+1:off+j));
    off = off + j;
end
if ~(isstruct(given) && isscalar(given)) || ~all(ismember(fieldnames(given), fieldnames(prior)))
    error('bvar:models:tvpvar_sv:badOption', ...
        'prior must be a struct whose fields are among those of res.prior');
end
fn = fieldnames(given);
for j = 1:numel(fn), prior.(fn{j}) = given.(fn{j}); end
check_prior(prior, n, nk, m);
if ~isempty(seed), rng(seed, 'twister'); end

y = reshape(Y', n*T, 1);
X = bvar.util.surform(kron(Z, ones(n, 1)));     % blkdiag(X_1, ..., X_T)
H = bvar.util.diffmat(T);
HtH = H'*H;       % a random-walk path with innovation covariance A has precision kron(HtH, inv(A))
e1 = sparse(1, 1, 1, T, T);     % the block of the first state, where the initial state enters
beta0_mean = prior.beta0_mean(:); iVbeta0 = prior.beta0_var\speye(nk);
l0_mean = prior.l0_mean(:);       iVl0 = prior.l0_var\speye(m);
h0_mean = prior.h0_mean(:);       iVh0 = prior.h0_var\speye(n);
sigh2_nu = prior.sigh2_nu(:);     sigh2_S0 = prior.sigh2_S0(:);

% positions of the free elements of L_t in blkdiag(L_1, ..., L_T), of the columns of
% blkdiag(E_1, ..., E_T) and of Sig_t in blkdiag(Sig_1, ..., Sig_T)
L_id = nonzeros(tril(reshape(1:n^2, n, n), -1)');
r_pos = mod(L_id - 1, n) + 1; c_pos = (L_id - r_pos)/n + 1;
tn = (0:T-1)'*n; tm = (0:T-1)'*m;
iL = [(1:n*T)'; reshape(tn + r_pos', [], 1)]; jL = [(1:n*T)'; reshape(tn + c_pos', [], 1)];
iE = reshape(tn + r_pos', [], 1); jE = reshape(tm + (1:m), [], 1);
[ir, ic] = ndgrid(1:n, 1:n);
idS = sub2ind([n*T n*T], ir(:) + tn', ic(:) + tn');

% starting values
l = zeros(T*m, 1); h = zeros(T, n);
Q = 1e-4*eye(nk); sigh2 = 1e-4*ones(n, 1);
S = cell(1, n-1); iSj = cell(1, n-1);
for j = 1:n-1, S{j} = 1e-4*eye(j); end
h0 = h0_mean;

A_sum = zeros(nk, T); l_sum = zeros(m, T); h_sum = zeros(T, n); Sig_sum = zeros(n*n, T);
Q_sum = zeros(nk); S_sum = zeros(m); sigh2_sum = zeros(n, 1);
if keep_draws
    dr = struct('A', zeros(nsim, nk, q), 'l', zeros(nsim, m, q), 'h', zeros(nsim, n, q), ...
        'Sig', zeros(nsim, n, n, q), 'Q', zeros(nsim, nk, nk), 'S', zeros(nsim, m, m), ...
        'sigh2', zeros(nsim, n));
end
for isim = 1:burnin + nsim
    % 1. the path of beta_t, with beta_0 integrated out: beta_1 ~ N(beta0_mean, beta0_var + Q)
    Lb = big_L(l, iL, jL, m, n, T);
    iSig = Lb'*sparse(1:n*T, 1:n*T, exp(-reshape(h', n*T, 1)))*Lb;
    iQ = Q\eye(nk);
    iV1 = (prior.beta0_var + Q)\eye(nk);
    XiSig = X'*iSig;
    Cb = chol(kron(HtH, iQ) + kron(e1, iV1 - iQ) + XiSig*X, 'lower');
    rhs = zeros(T*nk, 1); rhs(1:nk) = iV1*beta0_mean;
    beta_hat = Cb'\(Cb\(rhs + XiSig*y));
    beta = beta_hat + Cb'\randn(T*nk, 1);

    % 2. the path of l_t, with l_0 integrated out: e_t = E_t*l_t + u_t, u_t ~ N(0,
    % diag(exp(h_t))), and l_1 ~ N(l0_mean, l0_var + S)
    e = y - X*beta;
    U = reshape(e, n, T)';
    E = sparse(iE, jE, reshape(-U(:, c_pos), [], 1), n*T, m*T);
    iD = sparse(1:n*T, 1:n*T, exp(-reshape(h', n*T, 1)));
    for j = 1:n-1, iSj{j} = S{j}\eye(j); end
    iS = sparse(blkdiag(iSj{:}));
    iV1 = (prior.l0_var + blkdiag(S{:}))\eye(m);
    EiD = E'*iD;
    Cl = chol(kron(HtH, iS) + kron(e1, iV1 - iS) + EiD*E, 'lower');
    rhs = zeros(T*m, 1); rhs(1:m) = iV1*l0_mean;
    l_hat = Cl'\(Cl\(rhs + EiD*e));
    l = l_hat + Cl'\randn(T*m, 1);

    % 3. the paths of h_it
    Lb = big_L(l, iL, jL, m, n, T);
    ystar = log(reshape(Lb*e, n, T)'.^2 + 1e-4);
    for i = 1:n
        h(:, i) = bvar.sv.ksc_rw_h0(ystar(:, i), h(:, i), sigh2(i), h0(i));
    end

    % 4. beta_0 given beta_1, l_0 given l_1 and h_0 given h_1
    Cb0 = chol(iVbeta0 + iQ, 'lower');
    b0_hat = Cb0'\(Cb0\(iVbeta0*beta0_mean + iQ*beta(1:nk)));
    beta0 = b0_hat + Cb0'\randn(nk, 1);
    Cl0 = chol(iVl0 + iS, 'lower');
    l0_hat = Cl0'\(Cl0\(iVl0*l0_mean + iS*l(1:m)));
    l0 = l0_hat + Cl0'\randn(m, 1);
    isigh2 = sparse(1:n, 1:n, 1./sigh2);
    Ch0 = chol(iVh0 + isigh2, 'lower');
    h0_hat = Ch0'\(Ch0\(iVh0*h0_mean + isigh2*h(1, :)'));
    h0 = h0_hat + Ch0'\randn(n, 1);

    % 5. Q, the blocks of S and sigh2
    bmat = reshape(beta, nk, T);
    db = bmat - [beta0, bmat(:, 1:end-1)];
    Q = iwishrnd(prior.Q_S0 + db*db', prior.Q_nu + T);
    lmat = reshape(l, m, T);
    dl = lmat - [l0, lmat(:, 1:end-1)];
    off = 0;
    for j = 1:n-1
        dlj = dl(off+1:off+j, :);
        S{j} = iwishrnd(prior.S_S0{j} + dlj*dlj', prior.S_nu(j) + T);
        off = off + j;
    end
    dh = h - [h0'; h(1:end-1, :)];
    sigh2 = bvar.util.igrnd(sigh2_nu + T/2, sigh2_S0 + .5*sum(dh.^2, 1)');

    if isim > burnin
        isave = isim - burnin;
        M = Lb\sparse(1:n*T, 1:n*T, exp(reshape(h', n*T, 1)/2));     % M_t = L_t\D_t^(1/2)
        SigB = M*M';                                                  % blkdiag(Sig_1, ..., Sig_T)
        Sigt = reshape(full(SigB(idS)), n*n, T);
        Sfull = blkdiag(S{:});
        A_sum = A_sum + bmat; l_sum = l_sum + lmat; h_sum = h_sum + h;
        Sig_sum = Sig_sum + Sigt;
        Q_sum = Q_sum + Q; S_sum = S_sum + Sfull; sigh2_sum = sigh2_sum + sigh2;
        if keep_draws
            dr.A(isave, :, :) = bmat(:, tkeep);
            dr.l(isave, :, :) = lmat(:, tkeep);
            dr.h(isave, :, :) = h(tkeep, :)';
            dr.Sig(isave, :, :, :) = reshape(Sigt(:, tkeep), n, n, q);
            dr.Q(isave, :, :) = Q;
            dr.S(isave, :, :) = Sfull;
            dr.sigh2(isave, :) = sigh2';
        end
    end
end
res = struct('s2', s2, 'prior', prior);
res.A_mean = reshape(A_sum/nsim, k, n, T);
res.l_mean = l_sum'/nsim;
res.h_mean = h_sum/nsim;
res.Sig_mean = permute(reshape(Sig_sum/nsim, n, n, T), [3 1 2]);
res.Q_mean = Q_sum/nsim; res.S_mean = S_sum/nsim; res.sigh2_mean = sigh2_sum/nsim;
res.nsim = nsim; res.burnin = burnin; res.seed = seed; res.p = p; res.tkeep = tkeep;
if keep_draws, res.draws = dr; end
end

function Lb = big_L(l, iL, jL, m, n, T)
% sparse blkdiag(L_1, ..., L_T) from the stacked free elements l
Lb = sparse(iL, jL, [ones(n*T, 1); reshape(reshape(l, m, T)', [], 1)], n*T, n*T);
end

function check_prior(prior, n, nk, m)
% errors unless every field of the prior has its size and each covariance or scale matrix is
% symmetric positive definite
isvec = @(x, d) isnumeric(x) && numel(x) == d && all(isfinite(x(:)));
isspd = @(A, d) isnumeric(A) && isequal(size(A), [d d]) && all(isfinite(A(:))) ...
    && max(abs(A - A'), [], 'all') <= 1e-10*max(abs(A), [], 'all') && min(eig(full(A + A')/2)) > 0;
ok = isvec(prior.beta0_mean, nk) && isspd(prior.beta0_var, nk) && isvec(prior.l0_mean, m) ...
    && isspd(prior.l0_var, m) && isvec(prior.h0_mean, n) && isspd(prior.h0_var, n) ...
    && isvec(prior.Q_nu, 1) && prior.Q_nu > nk - 1 && isspd(prior.Q_S0, nk) ...
    && isvec(prior.S_nu, n - 1) && all(prior.S_nu(:)' > (1:n-1) - 1) && iscell(prior.S_S0) ...
    && numel(prior.S_S0) == n - 1 && isvec(prior.sigh2_nu, n) && all(prior.sigh2_nu(:) > 0) ...
    && isvec(prior.sigh2_S0, n) && all(prior.sigh2_S0(:) > 0);
for j = 1:n-1
    ok = ok && isspd(prior.S_S0{j}, j);
end
if ~ok
    error('bvar:models:tvpvar_sv:badOption', ['a field of prior has the wrong size, or a ' ...
        'covariance or scale matrix is not symmetric positive definite']);
end
end
