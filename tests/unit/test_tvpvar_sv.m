function test_tvpvar_sv
% bvar.models.tvpvar_sv against the sampler of the book's estimate_TVPVAR.m, frozen below with
% the initial states integrated out of its two path draws: draw for draw under one seed when the
% frozen sampler calls bvar.sv.ksc_rw_h0, and to rounding error when it calls the book's own
% SVRW.m; against the same chain in dense algebra; its default prior against explicit loops; its
% outputs; and the errors
rng(20261218, 'twister');
n = 3; p = 2; T = 50; k = 1 + n*p; nk = n*k; m = n*(n-1)/2;
A1 = [.5 .1 0; .1 .4 .1; .2 0 .6];
Atrue = [.1*ones(1, n); A1'; zeros(n*(p-1), n)];
Yfull = bvar.util.simulate_var(Atrue, .5*eye(n) + .2*ones(n), T + 4);
Yfull(:, 2) = 3*Yfull(:, 2);          % unequal scales, so that s2(i)/s2(j) is far from one
Y0 = Yfull(1:4, :); Y = Yfull(5:end, :);
near = @(a, b) isequal(size(a), size(b)) && max(abs(a(:) - b(:))) <= 1e-13*max(abs(b(:)));

%% 1. the default prior against explicit loops, with the defaults and with every constant set
s2 = bvar.priors.resid_var_ar4(Y0, Y);
for cs = [.2^2 .1^2 100 .01 .01; .3^2 .15^2 50 .02 .2]'
    if cs(1) == .2^2
        lev = []; res = bvar.models.tvpvar_sv(Y0, Y, p, 'nsim', 1, 'burnin', 0);
    else
        lev = [1 3];
        res = bvar.models.tvpvar_sv(Y0, Y, p, 'lev', lev, 'c1', cs(1), 'c2', cs(2), ...
            'c3', cs(3), 'kQ', cs(4), 'kS', cs(5), 'nsim', 1, 'burnin', 0);
    end
    B0 = zeros(k, n); V = zeros(k, n); Vq = zeros(k, n);
    for i = 1:n
        V(1, i) = cs(3); Vq(1, i) = s2(i);
        if any(lev == i), B0(1 + i, i) = 1; end
        for l = 1:p
            for j = 1:n
                if i == j, v = cs(1)/l^2; else, v = cs(2)*s2(i)/(l^2*s2(j)); end
                V(1 + (l-1)*n + j, i) = v; Vq(1 + (l-1)*n + j, i) = v;
            end
        end
    end
    Vl = [s2(2)/s2(1); s2(3)/s2(1); s2(3)/s2(2)];      % elements (2,1), (3,1) and (3,2)
    pr = res.prior;
    assert(isequal(res.s2, s2) && isequal(pr.beta0_mean, B0(:)) && near(pr.beta0_var, ...
        diag(V(:))) && isequal(pr.l0_mean, zeros(m, 1)) && near(pr.l0_var, diag(Vl)) ...
        && isequal(pr.h0_mean, log(s2)) && isequal(pr.h0_var, 10*eye(n)), ...
        'tvpvar_sv: the prior of the initial states differs');
    assert(pr.Q_nu == 2*nk && near(pr.Q_S0, cs(4)^2*2*nk*diag(Vq(:))) && isequal(pr.S_nu, ...
        [2 3]) && near(pr.S_S0{1}, cs(5)^2*2*Vl(1)) && near(pr.S_S0{2}, ...
        cs(5)^2*3*diag(Vl(2:3))) && isequal(pr.sigh2_nu, 3*ones(n, 1)) ...
        && isequal(pr.sigh2_S0, .1*ones(n, 1)), 'tvpvar_sv: the prior of Q, S or sigh2 differs');
end

%% 2. the frozen sampler with bvar.sv.ksc_rw_h0 for its volatility step, draw for draw: under
% the default prior, and under a prior with every field given and full matrices
R = 12; burnin = 5; seed = 77;
core_h = @(ystar, h, h0, sigh2) bvar.sv.ksc_rw_h0(ystar, h, sigh2, h0);
Yb = [Y0(end-p+1:end, :); Y];
W = @(d) wishrnd(eye(d), d + 3)/(d + 3);                % a full covariance matrix
given = struct('beta0_mean', .1*randn(nk, 1), 'beta0_var', W(nk), 'l0_mean', randn(m, 1), ...
    'l0_var', W(m), 'h0_mean', randn(n, 1), 'h0_var', W(n), 'Q_nu', nk + 3.5, ...
    'Q_S0', 1e-3*W(nk), 'S_nu', [1.5 4], 'S_S0', {{.02, .01*W(2)}}, ...
    'sigh2_nu', [2; 3; 4], 'sigh2_S0', [.1; .2; .3]);
for ic = 1:2
    if ic == 1, opt = {'lev', 2}; else, opt = {'prior', given}; end
    res = bvar.models.tvpvar_sv(Y0, Y, p, opt{:}, 'nsim', R, 'burnin', burnin, 'seed', seed, ...
        'draws', true, 'tkeep', 1:T);
    if ic == 2, assert(isequal(res.prior, given), 'tvpvar_sv: the prior given is not used'); end
    rng(seed, 'twister');
    [b_beta, b_l, b_h, b_Sig, b_Q, b_S, b_sigh2] = book_tvpvar(Yb, p, res.prior, R, burnin, ...
        core_h);
    d = res.draws;
    assert(isequal(d.A, reshape(b_beta, R, nk, T)), 'tvpvar_sv: beta differs, case %d', ic);
    assert(isequal(d.l, reshape(b_l, R, m, T)), 'tvpvar_sv: l differs, case %d', ic);
    assert(isequal(d.h, permute(b_h, [1 3 2])), 'tvpvar_sv: h differs, case %d', ic);
    assert(isequal(d.Sig, reshape(b_Sig, R, n, n, T)), 'tvpvar_sv: Sig differs, case %d', ic);
    assert(isequal(d.Q, reshape(b_Q, R, nk, nk)) && isequal(d.S, reshape(b_S, R, m, m)) ...
        && isequal(d.sigh2, b_sigh2), 'tvpvar_sv: Q, S or sigh2 differs, case %d', ic);
end

%% 3. the frozen sampler with the book's own SVRW.m, whose arithmetic differs from
% that of bvar.sv.ksc_rw_h0 in the last digits; res and the b_ draws are those of the prior given
rng(seed, 'twister');
[s_beta, s_l, s_h, s_Sig, s_Q, s_S, s_sigh2] = book_tvpvar(Yb, p, res.prior, R, burnin, @SVRW);
dmax = @(a, b) max(abs(a(:) - b(:)));
assert(dmax(s_beta, b_beta) < 1e-8 && dmax(s_l, b_l) < 1e-8 && dmax(s_h, b_h) < 1e-8 ...
    && dmax(s_Sig, b_Sig) < 1e-8 && dmax(s_Q, b_Q) < 1e-8 && dmax(s_S, b_S) < 1e-8 ...
    && dmax(s_sigh2, b_sigh2) < 1e-8, 'tvpvar_sv: the draws differ from those of the book');

%% 4. the outputs: the posterior means are the means of the draws, Sig_t follows from l_t and
% h_t, the default tkeep is the last period, and the means do not depend on 'draws'
assert(near(res.A_mean, reshape(mean(d.A, 1), k, n, T)) && near(res.l_mean, ...
    permute(mean(d.l, 1), [3 2 1])) && near(res.h_mean, permute(mean(d.h, 1), [3 2 1])) ...
    && near(res.Sig_mean, permute(mean(d.Sig, 1), [4 2 3 1])) && near(res.Q_mean, ...
    reshape(mean(d.Q, 1), nk, nk)) && near(res.S_mean, reshape(mean(d.S, 1), m, m)) ...
    && near(res.sigh2_mean, mean(d.sigh2, 1)'), 'tvpvar_sv: a posterior mean differs');
for t = [1 17 T]
    for r = [1 R]
        L = eye(n); L(2, 1) = d.l(r, 1, t); L(3, 1) = d.l(r, 2, t); L(3, 2) = d.l(r, 3, t);
        Sig = L\diag(exp(d.h(r, :, t)))/L';
        assert(near(reshape(d.Sig(r, :, :, t), n, n), Sig), ...
            'tvpvar_sv: Sig_t is not that of l_t and h_t');
    end
end
assert(isequal(res.S_mean(1, 2:3), [0 0]) && isequal(res.S_mean(2:3, 1), [0; 0]), ...
    'tvpvar_sv: S is not block diagonal');
r1 = bvar.models.tvpvar_sv(Y0, Y, p, 'prior', given, 'nsim', R, 'burnin', burnin, 'seed', seed, ...
    'draws', true);
r0 = bvar.models.tvpvar_sv(Y0, Y, p, 'prior', given, 'nsim', R, 'burnin', burnin, 'seed', seed);
assert(isequal(r1.tkeep, T) && isequal(r1.draws.A, d.A(:, :, T)) && isequal(r1.draws.l, ...
    d.l(:, :, T)) && isequal(r1.draws.h, d.h(:, :, T)) && isequal(r1.draws.Sig, ...
    d.Sig(:, :, :, T)) && isequal(r1.draws.Q, d.Q), 'tvpvar_sv: the default tkeep differs');
assert(~isfield(r0, 'draws') && isequal(r0, rmfield(r1, 'draws')), ...
    'tvpvar_sv: the result without draws differs');
r2 = bvar.models.tvpvar_sv(Y0, Y, p, 'prior', given, 'nsim', R, 'burnin', burnin, 'seed', seed, ...
    'draws', true, 'tkeep', [T 3 3]);
assert(isequal(r2.draws.A, d.A(:, :, [T 3 3])) && isequal(r2.draws.Sig, ...
    d.Sig(:, :, :, [T 3 3])), 'tvpvar_sv: tkeep in another order differs');
r3 = bvar.models.tvpvar_sv(Y0, Y, p, 'prior', struct('Q_nu', 2*nk), 'nsim', 2, 'burnin', 1, ...
    'seed', 5);
r4 = bvar.models.tvpvar_sv(Y0, Y, p, 'nsim', 2, 'burnin', 1, 'seed', 5);
assert(isequal(r3, r4), 'tvpvar_sv: a prior field equal to its default changes the result');

%% 5. the same chain in dense algebra, one period at a time, with two and with three variables
for nd = [2 3]
    pd = 3 - nd + 1; Td = 12; md = nd*(nd-1)/2; nkd = nd*(1 + nd*pd);
    Yd = Yfull(1:4 + Td, 1:nd);
    res = bvar.models.tvpvar_sv(Yd(1:4, :), Yd(5:end, :), pd, 'lev', 1, 'nsim', 4, 'burnin', 2, ...
        'seed', 9, 'draws', true, 'tkeep', 1:Td);
    rng(9, 'twister');
    dd = dense_chain(Yd(1:4, :), Yd(5:end, :), pd, res.prior, 4, 2);
    d = res.draws;
    issize = @(x, varargin) isequal(size(x), size(zeros(varargin{:})));
    assert(issize(d.A, 4, nkd, Td) && issize(d.l, 4, md, Td) && issize(d.h, 4, nd, Td) ...
        && issize(d.Sig, 4, nd, nd, Td) && issize(d.Q, 4, nkd, nkd) && issize(d.S, 4, md, md) ...
        && issize(d.sigh2, 4, nd), 'tvpvar_sv: the draws have the wrong size, n = %d', nd);
    assert(dmax(d.A, dd.A) < 1e-8 && dmax(d.l, dd.l) < 1e-8 && dmax(d.h, dd.h) < 1e-8 ...
        && dmax(d.Sig, dd.Sig) < 1e-8 && dmax(d.Q, dd.Q) < 1e-8 && dmax(d.S, dd.S) < 1e-8 ...
        && dmax(d.sigh2, dd.sigh2) < 1e-8, 'tvpvar_sv: the dense chain differs, n = %d', nd);
end

%% 6. the errors
expect_error('bvar:models:tvpvar_sv:badData', { ...
    @() bvar.models.tvpvar_sv(Y0(:, 1), Y(:, 1), 2), 'one variable';
    @() bvar.models.tvpvar_sv(Y0(:, 1:2), Y, 2), 'Y0 with too few columns';
    @() bvar.models.tvpvar_sv(Y0(1:3, :), Y, 2), 'Y0 with too few rows';
    @() bvar.models.tvpvar_sv(Y0, Y(1:4, :), 2), 'Y with four rows';
    @() bvar.models.tvpvar_sv(Y0, [Y; NaN(1, n)], 2), 'NaN in Y'});
bad = @(f, v) bvar.models.tvpvar_sv(Y0, Y, 2, 'prior', struct(f, {v}));
expect_error('bvar:models:tvpvar_sv:badOption', { ...
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'shrink', 1), 'an unknown option';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'nsim'), 'an option without a value';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'lev', 4), 'lev outside the columns';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'c1', 0), 'c1 = 0';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'c2', -1), 'c2 < 0';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'c3', []), 'an empty c3';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'kQ', 0), 'kQ = 0';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'kS', Inf), 'an infinite kS';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'nsim', 0), 'nsim = 0';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'burnin', 2.5), 'a fractional burnin';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'draws', 'yes'), 'draws that is not true or false';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'tkeep', T + 1), 'tkeep outside the rows';
    @() bvar.models.tvpvar_sv(Y0, Y, 2, 'prior', 1), 'a prior that is not a struct';
    @() bad('Q_mean', 1), 'a prior field that does not exist';
    @() bad('beta0_mean', zeros(nk - 1, 1)), 'beta0_mean of the wrong length';
    @() bad('beta0_var', eye(nk - 1)), 'beta0_var of the wrong size';
    @() bad('l0_var', -eye(m)), 'l0_var that is not positive definite';
    @() bad('h0_var', [1 2 0; 0 1 0; 0 0 1]), 'h0_var that is not symmetric';
    @() bad('Q_nu', nk - 1), 'Q_nu that leaves the prior of Q improper';
    @() bad('Q_S0', zeros(nk)), 'Q_S0 = 0';
    @() bad('S_nu', [1 1]), 'S_nu that leaves the prior of S_2 improper';
    @() bad('S_S0', {1}), 'S_S0 with one block';
    @() bad('S_S0', {1, 1}), 'S_S0 whose second block is a scalar';
    @() bad('sigh2_nu', [3; 3]), 'sigh2_nu of the wrong length';
    @() bad('sigh2_S0', [.1; 0; .1]), 'sigh2_S0 with a zero'});
fprintf('PASS test_tvpvar_sv\n');
end

function out = dense_chain(Y0, Y, p, pr, nsim, burnin)
% the chain of bvar.models.tvpvar_sv in dense algebra, with each matrix of the model built one
% period at a time from its definition; the starting values are those of the function
[T, n] = size(Y); k = 1 + n*p; nk = n*k; m = n*(n-1)/2;
Yall = [Y0(end-p+1:end, :); Y];
Xt = cell(T, 1);                                    % X_t = kron(I_n, x_t')
for t = 1:T
    x = 1;
    for lag = 1:p, x = [x, Yall(p + t - lag, :)]; end %#ok<AGROW>
    Xt{t} = kron(eye(n), x);
end
D1 = eye(T) - diag(ones(T-1, 1), -1);               % the first difference of a path
Hb = kron(D1, eye(nk)); Hl = kron(D1, eye(m));
l = zeros(m, T); h = zeros(T, n); Q = 1e-4*eye(nk); Sm = 1e-4*eye(m); sigh2 = 1e-4*ones(n, 1);
h0 = pr.h0_mean;
out = struct('A', zeros(nsim, nk, T), 'l', zeros(nsim, m, T), 'h', zeros(nsim, n, T), ...
    'Sig', zeros(nsim, n, n, T), 'Q', zeros(nsim, nk, nk), 'S', zeros(nsim, m, m), ...
    'sigh2', zeros(nsim, n));
for isim = 1:burnin + nsim
    % beta: N(K\c, inv(K)) with beta_0 integrated out, so that beta_1 ~ N(beta0_mean,
    % beta0_var + Q) and the later increments are N(0, Q): K = Hb'*P*Hb + sum of
    % X_t'*inv(Sig_t)*X_t
    P = blkdiag(inv(pr.beta0_var + Q), kron(eye(T-1), inv(Q)));
    K = Hb'*P*Hb; c = Hb'*P*[pr.beta0_mean; zeros((T-1)*nk, 1)];
    for t = 1:T
        iSig = unit_lower(l(:, t), n)'*diag(exp(-h(t, :)))*unit_lower(l(:, t), n);
        id = (t-1)*nk + (1:nk);
        K(id, id) = K(id, id) + Xt{t}'*iSig*Xt{t};
        c(id) = c(id) + Xt{t}'*iSig*Y(t, :)';
    end
    C = chol((K + K')/2, 'lower');
    beta = reshape(C'\(C\c) + C'\randn(T*nk, 1), nk, T);
    % l: row i of L_t*e_t = u_t reads e_i = -sum over j < i of l_ij*e_j + u_i
    % with l_0 integrated out: l_1 ~ N(l0_mean, l0_var + S)
    P = blkdiag(inv(pr.l0_var + Sm), kron(eye(T-1), inv(Sm)));
    K = Hl'*P*Hl; c = Hl'*P*[pr.l0_mean; zeros((T-1)*m, 1)];
    e = zeros(n, T);
    for t = 1:T
        e(:, t) = Y(t, :)' - Xt{t}*beta(:, t);
        Et = zeros(n, m); pos = 0;
        for i = 2:n
            for j = 1:i-1
                pos = pos + 1; Et(i, pos) = -e(j, t);
            end
        end
        id = (t-1)*m + (1:m);
        K(id, id) = K(id, id) + Et'*diag(exp(-h(t, :)))*Et;
        c(id) = c(id) + Et'*diag(exp(-h(t, :)))*e(:, t);
    end
    C = chol((K + K')/2, 'lower');
    l = reshape(C'\(C\c) + C'\randn(T*m, 1), m, T);
    % h, one equation at a time
    u = zeros(T, n);
    for t = 1:T, u(t, :) = (unit_lower(l(:, t), n)*e(:, t))'; end
    for i = 1:n
        h(:, i) = bvar.sv.ksc_rw_h0(log(u(:, i).^2 + 1e-4), h(:, i), sigh2(i), h0(i));
    end
    % the initial states given the first states: prior times the density of the first state
    K = inv(pr.beta0_var) + inv(Q); C = chol((K + K')/2, 'lower');
    beta0 = C'\(C\(pr.beta0_var\pr.beta0_mean + Q\beta(:, 1))) + C'\randn(nk, 1);
    K = inv(pr.l0_var) + inv(Sm); C = chol((K + K')/2, 'lower');
    l0 = C'\(C\(pr.l0_var\pr.l0_mean + Sm\l(:, 1))) + C'\randn(m, 1);
    K = inv(pr.h0_var) + diag(1./sigh2); C = chol((K + K')/2, 'lower');
    h0 = C'\(C\(pr.h0_var\pr.h0_mean + h(1, :)'./sigh2)) + C'\randn(n, 1);
    % Q, the blocks of S and sigh2
    SS = (beta(:, 1) - beta0)*(beta(:, 1) - beta0)';
    for t = 2:T, SS = SS + (beta(:, t) - beta(:, t-1))*(beta(:, t) - beta(:, t-1))'; end
    Q = iwishrnd(pr.Q_S0 + SS, pr.Q_nu + T);
    Sm = zeros(m); pos = 0;
    for j = 1:n-1
        id = pos + (1:j); pos = pos + j;
        SS = (l(id, 1) - l0(id))*(l(id, 1) - l0(id))';
        for t = 2:T, SS = SS + (l(id, t) - l(id, t-1))*(l(id, t) - l(id, t-1))'; end
        Sm(id, id) = iwishrnd(pr.S_S0{j} + SS, pr.S_nu(j) + T);
    end
    ss = (h(1, :)' - h0).^2;
    for t = 2:T, ss = ss + (h(t, :) - h(t-1, :))'.^2; end
    sigh2 = 1./gamrnd(pr.sigh2_nu + T/2, 1./(pr.sigh2_S0 + ss/2));
    if isim > burnin
        r = isim - burnin;
        out.A(r, :, :) = beta; out.l(r, :, :) = l; out.h(r, :, :) = h';
        for t = 1:T
            iL = inv(unit_lower(l(:, t), n));
            out.Sig(r, :, :, t) = iL*diag(exp(h(t, :)))*iL';
        end
        out.Q(r, :, :) = Q; out.S(r, :, :) = Sm; out.sigh2(r, :) = sigh2';
    end
end
end

function L = unit_lower(l, n)
% the unit lower triangular matrix with free elements l = (l_21, l_31, l_32, ...)'
L = eye(n); pos = 0;
for i = 2:n
    for j = 1:i-1
        pos = pos + 1; L(i, j) = l(pos);
    end
end
end

function expect_error(id, cases)
% each call in the first column of cases must raise the error id
for ib = 1:size(cases, 1)
    try
        cases{ib, 1}();
        error('test_tvpvar_sv:noError', '%s should have errored', cases{ib, 2});
    catch err
        assert(strcmp(err.identifier, id), 'wrong identifier for %s: %s', cases{ib, 2}, ...
            err.identifier);
    end
end
end

function [store_beta, store_l, store_h, store_Sig_t, store_Q, store_S, ...
    store_sigh2, store_beta0, store_l0, store_h0] ...
        = book_tvpvar(Y, p, prior, nsim, burnin, svstep)
% frozen from code/matlab/chapter13/estimate_TVPVAR.m of the repository
% bayesian-macroeconometrics at 45ab67a, with its local functions; the changes are the name,
% the help text, which is left out, the argument svstep, which stands for SVRW at its one
% call, and the initial states integrated out of the draws of the two paths: in each, the
% line that sets the right-hand side, now two lines, and the line that sets the precision
[Tall, n] = size(Y);
k  = 1 + n*p;
nk = n*k;
m  = n*(n-1)/2;
T  = Tall - p;

% construct X and y
Yeff = Y(p+1:end, :);
X_tilde = zeros(T, n*p);
for i = 1:p
    X_tilde(:, (i-1)*n+1 : i*n) = Y(p-i+1 : end-i, :);
end
y = reshape(Yeff', n*T, 1);
X = SURform([ones(n*T, 1) kron(X_tilde, ones(n, 1))]);

% T x T first-difference operator H and its Gram matrix HtH = H'*H
% The random-walk precision on a stacked (T*r)-vector of states with inner
% covariance A is kron(HtH, inv(A)).
H   = speye(T) - sparse(2:T, 1:T-1, ones(T-1, 1), T, T);
HtH = H' * H;

% prior
beta0_mean = prior.beta0_mean(:);
iVbeta0    = prior.beta0_var \ speye(nk);
l0_mean    = prior.l0_mean(:);
iVl0       = prior.l0_var \ speye(m);
h0_mean    = prior.h0_mean(:);
iVh0       = prior.h0_var \ speye(n);
Q_nu       = prior.Q_nu;
Q_S0       = prior.Q_S0;
S_nu       = prior.S_nu;
S_S0       = prior.S_S0;
sigh2_nu   = prior.sigh2_nu(:);
sigh2_S0   = prior.sigh2_S0(:);

% indices of free entries below diagonal of L, eq-by-eq order:
L_id = nonzeros(tril(reshape(1:n^2, n, n), -1)');

% initialize chain at zero states (h = 0 implies sigma = 1) with tiny
% innovation covariances so the first beta draw is heavily smoothed.
l = zeros(T*m, 1);
h = zeros(T, n);
Q = 1e-4 * eye(nk);
sigh2 = 1e-4 * ones(n, 1);
S = cell(n-1, 1);
for ii = 1:n-1
    S{ii} = 1e-4 * eye(ii);
end

% initial conditions
beta0 = beta0_mean;
l0    = l0_mean;
h0    = h0_mean;

% storage
store_beta  = zeros(nsim, T*nk);
store_l     = zeros(nsim, T*m);
store_h     = zeros(nsim, T, n);
populate_Sig = (n*n*T*nsim < 5e7);
if populate_Sig
    store_Sig_t = zeros(nsim, n*n, T);
else
    store_Sig_t = [];
end
store_Q     = zeros(nsim, nk*nk);
store_S     = zeros(nsim, m*m);
store_sigh2 = zeros(nsim, n);
store_beta0 = zeros(nsim, nk);
store_l0    = zeros(nsim, m);
store_h0    = zeros(nsim, n);

% MCMC starts here
for isim = 1:nsim + burnin
    % sample beta
    iSig_big = build_iSig(l, h, n, T, L_id);
    iQ = Q \ eye(nk);
    HiQH = kron(HtH, iQ);
    rhs_b = zeros(T*nk, 1);
    iV1 = (prior.beta0_var + Q) \ eye(nk);
    rhs_b(1:nk) = iV1 * beta0_mean;
    XiSig = X' * iSig_big;
    Kbeta = HiQH + kron(sparse(1, 1, 1, T, T), iV1 - iQ) + XiSig * X;
    Cb = chol(Kbeta, 'lower');
    beta_hat = Cb' \ (Cb \ (rhs_b + XiSig * y));
    beta = beta_hat + Cb' \ randn(T*nk, 1);

    % sample l
    eps_full = y - X * beta;
    U = reshape(eps_full, n, T)';
    E_big = build_E(U, n, T, L_id);
    iD = sparse(1:n*T, 1:n*T, exp(-reshape(h', n*T, 1)));
    % Block-diagonal S^{-1} (m x m), with blocks S_i^{-1}
    [iS_I, iS_J, iS_V] = blockdiag_inv_triplets(S);
    iSmat   = sparse(iS_I, iS_J, iS_V, m, m);
    HliSHl  = kron(HtH, iSmat);
    rhs_l = zeros(T*m, 1);
    iV1 = (prior.l0_var + blkdiag(S{:})) \ eye(m);
    rhs_l(1:m) = iV1 * l0_mean;
    EiD = E_big' * iD;
    Kl = HliSHl + kron(sparse(1, 1, 1, T, T), iV1 - iSmat) + EiD * E_big;
    Cl = chol(Kl, 'lower');
    l_hat = Cl' \ (Cl \ (rhs_l + EiD * eps_full));
    l = l_hat + Cl' \ randn(T*m, 1);

    % sample h equation by equation (eps_full unchanged since beta fixed)
    Eorth = reshape(build_L(l, n, T, L_id) * eps_full, n, T)';
    ystar = log(Eorth.^2 + 1e-4);
    for ii = 1:n
        h(:, ii) = svstep(ystar(:, ii), h(:, ii), h0(ii), sigh2(ii));
    end

    % sample beta0, l0, h0 (with diffuse priors); reuse iQ and iSmat
    Kb0 = iVbeta0 + iQ;
    Cb0 = chol(Kb0, 'lower');
    b0_hat = Cb0' \ (Cb0 \ (iVbeta0 * beta0_mean + iQ * beta(1:nk)));
    beta0 = b0_hat + Cb0' \ randn(nk, 1);

    Kl0 = iVl0 + iSmat;
    Cl0 = chol(Kl0, 'lower');
    l0_hat = Cl0' \ (Cl0 \ (iVl0 * l0_mean + iSmat * l(1:m)));
    l0 = l0_hat + Cl0' \ randn(m, 1);

    isigh2 = sparse(1:n, 1:n, 1./sigh2);
    Kh0 = iVh0 + isigh2;
    Ch0 = chol(Kh0, 'lower');
    h0_hat = Ch0' \ (Ch0 \ (iVh0 * h0_mean + isigh2 * h(1, :)'));
    h0 = h0_hat + Ch0' \ randn(n, 1);

    % sample Q, S, sigh2
    bmat = reshape(beta, nk, T);
    db = bmat - [beta0, bmat(:, 1:end-1)];
    Q = iwishrnd(Q_S0 + db*db', Q_nu + T);
    lmat = reshape(l, m, T);
    dl = lmat - [l0, lmat(:, 1:end-1)];
    off = 0;
    for ii = 1:n-1
        di = ii;
        idx = off+1 : off+di;
        DLi = dl(idx, :);
        S{ii} = iwishrnd(S_S0{ii} + DLi*DLi', S_nu(ii) + T);
        off = off + di;
    end

    dh = h - [h0'; h(1:end-1, :)];
    sigh2 = 1 ./ gamrnd(sigh2_nu + T/2, ...
        1 ./ (sigh2_S0 + 0.5 * sum(dh.^2, 1)'));

    if isim > burnin
        isave = isim - burnin;
        store_beta(isave, :) = beta';
        store_l(isave, :)    = l';
        store_h(isave, :, :) = h;
        store_Q(isave, :)    = Q(:)';
        Sfull = zeros(m, m);
        off = 0;
        for ii = 1:n-1
            di = ii;
            Sfull(off+1:off+di, off+1:off+di) = S{ii};
            off = off + di;
        end
        store_S(isave, :)     = Sfull(:)';
        store_sigh2(isave, :) = sigh2';
        store_beta0(isave, :) = beta0';
        store_l0(isave, :)    = l0';
        store_h0(isave, :)    = h0';
        if populate_Sig
            L_big = build_L(l, n, T, L_id);
            D_sqrt = sparse(1:n*T, 1:n*T, exp(reshape(h', n*T, 1) / 2));
            M_big = L_big \ D_sqrt;    % M_t = L_t \ D_t^{1/2}
            Sig_big = M_big * M_big';  % blkdiag(Sigma_1, ..., Sigma_T)
            store_Sig_t(isave, :, :) = reshape(full(nonzeros(Sig_big)), n*n, T);
        end
    end

    if mod(isim, 1000) == 0
        fprintf('estimate_TVPVAR: iteration %d / %d\n', ...
                isim, nsim + burnin);
    end
end

end

%======================================================================
function iSig_big = build_iSig(l, h, n, T, L_id)
% Assemble sparse blkdiag(L_t' D_t^{-1} L_t, t=1..T), size (n*T) x (n*T).
L_big = build_L(l, n, T, L_id);
iD = sparse(1:n*T, 1:n*T, exp(-reshape(h', n*T, 1)));
iSig_big = L_big' * iD * L_big;
end

%======================================================================
function L_big = build_L(l, n, T, L_id)
% Assemble sparse L_big = blkdiag(L_1, ..., L_T), size (n*T) x (n*T),
% where each L_t is unit lower-triangular with free entries given by
% l_t (the t-th block of length m of the stacked vector l).
m = n*(n-1)/2;

% Position of each free l-entry within an n x n block
r_pos = mod(L_id - 1, n) + 1;         % row in {2, ..., n}
c_pos = (L_id - r_pos) / n + 1;       % col in {1, ..., n-1}

% Off-diagonal triplets of L_big = blkdiag(L_1, ..., L_T)
t_off_n = (0:T-1)' * n;               % T x 1
I = t_off_n + r_pos';                 % T x m
J = t_off_n + c_pos';                 % T x m
V = reshape(l, m, T)';                % T x m; row t is l_t'

% Sparse L_big: unit diagonal in each block plus the off-diagonal entries
diag_idx = (1:n*T)';
L_big = sparse([diag_idx; I(:)], [diag_idx; J(:)], ...
               [ones(n*T, 1); V(:)], n*T, n*T);
end

%======================================================================
function E_big = build_E(U, n, T, L_id)
% Assemble sparse E (n*T x m*T) block-diagonal with the n x m block
% E_t in slot t. E_t maps l_t to L_t * eps_t - eps_t, with row r_pos
% and column pos carrying the entry -eps_{c_pos(pos), t}.
m = n*(n-1)/2;

% Position of each free l-entry within an n x n block
r_pos = mod(L_id - 1, n) + 1;         % row in {2, ..., n}
c_pos = (L_id - r_pos) / n + 1;       % col in {1, ..., n-1}

% Triplets of E_big = blkdiag(E_1, ..., E_T)
t_off_n = (0:T-1)' * n;               % T x 1
t_off_m = (0:T-1)' * m;               % T x 1
I = t_off_n + r_pos';                 % T x m
J = t_off_m + (1:m);                  % T x m
V = -U(:, c_pos);                     % T x m

E_big = sparse(I(:), J(:), V(:), n*T, m*T);
end

%======================================================================
function [I, J, V] = blockdiag_inv_triplets(S)
% Build triplets (I,J,V) for sparse block-diagonal inverse of cell S.
% S{i} is i x i SPD; total size m = sum_{i=1}^{n-1} i.
nblocks = numel(S);
total_nnz = 0;
for i = 1:nblocks
    total_nnz = total_nnz + i*i;
end
I = zeros(total_nnz, 1);
J = zeros(total_nnz, 1);
V = zeros(total_nnz, 1);
ptr = 0;
off = 0;
for i = 1:nblocks
    di = i;
    iSi = S{i} \ eye(di);
    [ii, jj] = ndgrid(off + (1:di), off + (1:di));
    nz = di*di;
    I(ptr+1 : ptr+nz) = ii(:);
    J(ptr+1 : ptr+nz) = jj(:);
    V(ptr+1 : ptr+nz) = iSi(:);
    ptr = ptr + nz;
    off = off + di;
end
end

function Z = SURform(X)
% frozen from code/matlab/chapter13/SURform.m of the same repository at 45ab67a, without
% its help text
    if ~isnumeric(X) || ndims(X) ~= 2
        error('SURform:InputError', 'X must be a numeric 2-D matrix.');
    end

    [T, k] = size(X);

    % row indices: each t repeated k times
    row_idx = kron((1:T)', ones(k,1));

    % column indices: 1,2,...,T*k (block for each t is consecutive k columns)
    col_idx = (1:T*k)';

    % values: stack rows of X as (x_1', x_2', ..., x_T')'
    vals = reshape(X', T*k, 1);

    Z = sparse(row_idx, col_idx, vals, T, T*k);
end

function h = SVRW(ystar, h, h0, sigh2)
% frozen from code/matlab/chapter13/SVRW.m of the same repository at 45ab67a, without
% its help text
T = length(h);

% 7-component normal mixture approximation for log(chi^2_1)
pj    = [0.0073 .10556 .00002 .04395 .34001 .24566 .2575];
mj    = [-10.12999 -3.97281 -8.56686 2.77786 .61942 ...
          1.79518 -1.08819] - 1.2704;
sigj2 = [5.79596 2.61369 5.17950 .16735 .64009 ...
          .34023 1.26261];
sigj  = sqrt(sigj2);

% sample mixture indicators s_t in {1,...,7}
tmprand = rand(T, 1);
q = repmat(pj, T, 1) .* normpdf(repmat(ystar, 1, 7), ...
    repmat(h, 1, 7) + repmat(mj, T, 1), repmat(sigj, T, 1));
q = q ./ repmat(sum(q, 2), 1, 7);
cdfq = cumsum(q, 2);
s = sum(tmprand > cdfq, 2) + 1;
d_s = mj(s)';
iSig_s = sparse(1:T, 1:T, 1./sigj2(s));

% sample h with precision K_h = H'H/sigh2 + iSig_s, where (Hh)_1 = h_1
% and (Hh)_t = h_t - h_{t-1}; the term H'H*ones(T,1) = e_1 contributes
% h0/sigh2 to the first entry of the linear term
S1 = sparse(2:T, 1:(T-1), 1, T, T);
H  = speye(T) - S1;
HH = H'*H;
Kh = HH/sigh2 + iSig_s;
h_hat = Kh\(h0/sigh2*HH*ones(T, 1) + iSig_s*(ystar - d_s));
CKh = chol(Kh, 'lower');
h = h_hat + CKh'\randn(T, 1);
end
