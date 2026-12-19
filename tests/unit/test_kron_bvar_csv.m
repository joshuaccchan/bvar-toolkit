function test_kron_bvar_csv
% bvar.ml.kron_bvar_csv with 'rho_bnd': the prior ordinate of rho normalized over the bound;
% as the variance of the log-volatility goes to zero, the log marginal likelihood of
% bvar.models.var_ncp under the same prior on (A, Sig), with a bound that cuts off most of the
% prior of rho and without one; the share of rho candidates the reduced run accepts; and the
% errors
rng(20261219, 'twister');
n = 3; p = 2; T = 60;
Phi = [.5 .1 0; .1 .4 .1; 0 .1 .3];
CS = [1 0 0; .4 1 0; .2 .3 1]/2;
Yall = zeros(T+30, n);
for t = 2:T+30
    Yall(t,:) = Yall(t-1,:)*Phi' + (CS*randn(n,1))';
end
Y0 = Yall(27:30, :);  Y = Yall(31:end, :);
[~, X] = bvar.util.build_lags([Y0(end-p+1:end,:); Y], p);

% the prior of var_ncp at c1 on (A, Sig), and sigh2 ~ IG(1e6, 1e-2), near zero
c1 = .1;
[A0, VA0, ~, S0] = bvar.priors.niw(p, [c1 100], Y0, Y, 'mlvarsv_ncp');
pri = struct('A0', A0, 'VA0', VA0, 'nu0', n + 2, 'S0', S0, 'rho0', .98, 'Vrho', .05^2, ...
    'nuh0', 1e6, 'Sh0', 1e-2);
ncp = bvar.models.var_ncp(Y0, Y, p, 'c1', c1, 'nsim', 0);

% Chib's identity holds at any point: the posterior mean of (A, Sig) given h = 0, rho = .88 and
% sigh2 = 1e-8, the prior mean. With h = 0 the ordinate of (A, Sig) is exact.
iV = diag(1./VA0);
KA = iV + X'*X;
Ahat = KA\(iV*A0 + X'*Y);
Sig = (S0 + A0'*iV*A0 + Y'*Y - Ahat'*KA*Ahat)/(T + 1);
ns = 2000;
est = struct('nsims', ns, 'store_A', ns*Ahat, 'store_Sig', ns*Sig, 'store_h', zeros(ns, T), ...
    'store_theta', [.88*ones(ns, 1), 1e-8*ones(ns, 1)], 'state', struct('countrho', 0));

%% 1. the prior ordinate of rho is normalized over (-b, b); the other terms are unchanged.
%     The terms of the prior of sigh2 are of order 1e7 at nuh0 = 1e6, and the tolerance is
%     their rounding error.
mass = @(b) normcdf(b, .98, .05) - normcdf(-b, .98, .05);
rng(2, 'twister'); [~, o1] = bvar.ml.kron_bvar_csv(Y, X, pri, est, 'R', 100);
rng(2, 'twister'); [~, o2] = bvar.ml.kron_bvar_csv(Y, X, pri, est, 'R', 100, 'rho_bnd', .9);
assert(o1.llike == o2.llike && isequal(o1.lpost(1:2), o2.lpost(1:2)), ...
    'the bound changes the likelihood or the ordinates of (A, Sig) and sigh2');
assert(abs(o2.lpri - o1.lpri - log(mass(1)/mass(.9))) < 1e-8, ...
    'the prior of rho is not normalized over the bound');

%% 2. the limit sigh2 -> 0, where the likelihood does not depend on rho: the marginal
%     likelihood of var_ncp with and without the bound, which here holds 5.5% of the prior.
%     The tolerance allows for the Monte Carlo error and for the error of the grid of the
%     rho ordinate, which is largest when the density of rho is steep at the bound.
for b = {[], .9}
    rng(3, 'twister');
    if isempty(b{1})
        [ml, out] = bvar.ml.kron_bvar_csv(Y, X, pri, est, 'R', 1e4);
    else
        [ml, out] = bvar.ml.kron_bvar_csv(Y, X, pri, est, 'R', 1e4, 'rho_bnd', b{1});
    end
    assert(abs(ml - ncp.lml) < .2, ...
        'the log marginal likelihood is %.3f, and var_ncp gives %.3f', ml, ncp.lml);
end

%% 3. with the bound at .9 the reduced run rejects the candidates of rho above it
assert(out.countrho < .5*ns, 'the reduced run accepts %d of %d candidates', out.countrho, ns);

%% 4. the errors
for b = {1, 0, [.5 .6], 'a'}
    try
        bvar.ml.kron_bvar_csv(Y, X, pri, est, 'R', 10, 'rho_bnd', b{1});
        error('rho_bnd = %s should have errored', mat2str(b{1}));
    catch err
        assert(strcmp(err.identifier, 'bvar:ml:kron_bvar_csv:badOption'), ...
            'wrong identifier: %s', err.identifier);
    end
end
end
