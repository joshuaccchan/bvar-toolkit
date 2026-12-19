function test_forecast_simulate
% bvar.forecast.simulate must equal bvar.forecast.predictive at every horizon
% when the covariance is constant, must reduce to that case when the volatility
% is switched off, must scale the covariance by exp(h) when the log-volatility is
% held at a constant, must give with 'tvpsv' the moments of the companion form
% along the simulated path of the coefficients, L_t and h_t, must read the draws
% of bvar.models.tvpvar_sv in their own layout, and must check its arguments.
rng(20260921, 'twister');
n = 3; p = 2;
A = [0.2 -0.1 0.05; 0.5 0.1 0; 0.1 0.4 0.1; 0 0.2 0.5; 0.1 0 0; 0 0.1 0; 0 0 0.1];
CS = [1 0 0; .4 1 0; .2 .3 1]/2;
Sig = CS*CS';
ylag = [0.3 -0.2; 0.1 0.4; -0.5 0.2];
H = 4;
yobs = [0.2 0.1 -0.3; 0.4 -0.1 0.2; -0.1 0.3 0.1; 0.2 0.2 -0.2];
cfg = struct('ylag', ylag, 'H', H, 'yobs', yobs);

%% ---- 1. the constant-covariance case, against the closed form ----
[yh, ld, lj, sd] = bvar.forecast.simulate('gauss', struct('A', A, 'Sig', Sig), cfg);
[mu, sdx] = bvar.forecast.predictive(A(:)', reshape(Sig, 1, n, n), ylag, H);
mu = reshape(mu, n, H)';  sdx = reshape(sdx, n, H)';
assert(max(abs(yh(:) - mu(:))) < 1e-14, ...
    'gauss: the conditional means must equal those of bvar.forecast.predictive');
assert(max(abs(sd(:) - sdx(:))) < 1e-13, ...
    'gauss: the standard deviations must equal those of bvar.forecast.predictive');
    % and the densities follow from those two
want = -.5*log(2*pi*sdx.^2) - .5*((yobs - mu)./sdx).^2;
assert(max(abs(ld(:) - want(:))) < 1e-12, 'gauss: the log densities are wrong');
assert(all(isfinite(lj)), 'gauss: the joint log densities must be finite');

%% ---- 2. the two volatility models with their innovations switched off ----
d = struct('A', A, 'Sig', Sig, 'h_T', 0, 'phi', 0, 'sigh2', 0);
[~, ld2, lj2, sd2] = bvar.forecast.simulate('csv', d, cfg);
assert(max(abs(ld2(:) - ld(:))) < 1e-12 && max(abs(sd2(:) - sd(:))) < 1e-13 ...
    && max(abs(lj2 - lj)) < 1e-12, ...
    'csv with a fixed volatility must match the constant-covariance case');

B0 = inv(CS);                                   % so B0\diag(1)/B0' = CS*CS' = Sig
d = struct('A', A, 'impact', B0, 'h_T', zeros(1,n), 'phi', zeros(1,n), 'sig2', zeros(1,n));
[~, ld3, ~, sd3] = bvar.forecast.simulate('oisv', d, cfg);
assert(max(abs(ld3(:) - ld(:))) < 1e-10 && max(abs(sd3(:) - sd(:))) < 1e-11, ...
    'oisv with a fixed volatility must match the constant-covariance case');

%% ---- 3. a constant log-volatility scales the covariance by its exponential ----
c = 0.7;
d = struct('A', A, 'Sig', Sig, 'h_T', c, 'phi', 1, 'sigh2', 0);
[~, ~, ~, sd4] = bvar.forecast.simulate('csv', d, cfg);
assert(max(abs(sd4(:) - exp(c/2)*sd(:))) < 1e-12, ...
    'csv: a constant log-volatility must scale every standard deviation by exp(h/2)');

%% ---- 4. a volatility path enters the variance horizon by horizon ----
    % with phi = 0 the path is iid, so run many draws and check that the average
    % variance at h = 1 matches E[exp(h)]*Sig = exp(sigh2/2)*Sig
sigh2 = 0.5;
d = struct('A', A, 'Sig', Sig, 'h_T', 0, 'phi', 0, 'sigh2', sigh2);
R = 20000;  acc = zeros(1, n);
for r = 1:R
    [~, ~, ~, s1] = bvar.forecast.simulate('csv', d, cfg);
    acc = acc + s1(1,:).^2;
end
want1 = exp(sigh2/2)*diag(Sig)';
assert(max(abs(acc/R - want1)./want1) < .05, ...
    'csv: the average variance at the first horizon is off its expectation');

%% ---- 5. 'tvpsv': the coefficients, L_t and h_t are random walks ----
k = n*p + 1;  nk = n*k;  m = n*(n-1)/2;
l_T = [.4; .2; .3];  h_T = [-.3; .1; .2];
L_T = eye(n);  L_T([2 3 6]) = l_T;              % l_21, l_31, l_32
Q = 1e-3*toeplitz(.5.^(0:nk-1));  S = .02*toeplitz(.4.^(0:m-1));  sigh2 = [.1; .2; .05];

    % (a) with the drifts switched off it is the constant-covariance case
tiny = 1e-24;
d = struct('A', A, 'l_T', l_T, 'h_T', h_T, 'Q', tiny*eye(nk), 'S', tiny*eye(m), ...
    'sigh2', tiny*ones(n, 1));
[yh5, ld5, lj5, sd5] = bvar.forecast.simulate('tvpsv', d, cfg);
[yh0, ld0, lj0, sd0] = bvar.forecast.simulate('gauss', ...
    struct('A', A, 'Sig', L_T\diag(exp(h_T))/L_T'), cfg);
assert(max(abs(yh5(:) - yh0(:))) < 1e-9 && max(abs(sd5(:) - sd0(:))) < 1e-9 ...
    && max(abs(ld5(:) - ld0(:))) < 1e-9 && max(abs(lj5 - lj0)) < 1e-9, ...
    'tvpsv with the drifts switched off must match the constant-covariance case');

    % (b) given the path, the moments are those of the companion form; the path is
    % regenerated from the same seed in the documented order of the draws
d = struct('A', A, 'l_T', l_T, 'h_T', h_T, 'Q', Q, 'S', S, 'sigh2', sigh2);
rng(7, 'twister');
[yh6, ld6, lj6, sd6] = bvar.forecast.simulate('tvpsv', d, cfg);
next = randn;
rng(7, 'twister');
b = A(:);  l = l_T;  h = h_T;  CQ = chol(Q, 'lower');  CS = chol(S, 'lower');
z = ylag(:);  P = zeros(n*p);
mu = zeros(H, n);  sdx = zeros(H, n);  ldx = zeros(H, n);  ljx = zeros(H, 1);
for j = 1:H
    b = b + CQ*randn(nk, 1);  l = l + CS*randn(m, 1);  h = h + sqrt(sigh2).*randn(n, 1);
    Aj = reshape(b, k, n);
    F = [Aj(2:end,:)'; eye(n*(p-1)), zeros(n*(p-1), n)];
    L = eye(n);  L([2 3 6]) = l;
    z = [Aj(1,:)'; zeros(n*(p-1), 1)] + F*z;
    P = F*P*F';  P(1:n,1:n) = P(1:n,1:n) + L\diag(exp(h))/L';
    V = P(1:n,1:n);  u = yobs(j,:) - z(1:n)';
    mu(j,:) = z(1:n)';  sdx(j,:) = sqrt(diag(V))';
    ldx(j,:) = -.5*log(2*pi*diag(V)') - .5*u.^2./diag(V)';
    ljx(j) = -n/2*log(2*pi) - .5*log(det(V)) - .5*(u/V)*u';
end
assert(next == randn, 'tvpsv: a call must consume H*(n*k + m + n) standard normals');
assert(max(abs(yh6(:) - mu(:))) < 1e-11 && max(abs(sd6(:) - sdx(:))) < 1e-11 ...
    && max(abs(ld6(:) - ldx(:))) < 1e-10 && max(abs(lj6 - ljx)) < 1e-10, ...
    'tvpsv: the moments differ from those of the companion form along the same path');

    % (c) the draws of bvar.models.tvpvar_sv, in their own layout, with n = 4 so that
    % the elements of L_t differ in order by rows and by columns: with the drifts
    % switched off the first horizon has the covariance the sampler stores for T
n4 = 4;  k4 = n4 + 1;
Yall = bvar.util.simulate_var([zeros(1, n4); .5*eye(n4)], eye(n4), 34, zeros(1, n4));
res = bvar.models.tvpvar_sv(Yall(1:4,:), Yall(5:end,:), 1, 'nsim', 3, 'burnin', 2, ...
    'seed', 1, 'draws', true);
c1 = struct('ylag', Yall(end,:)', 'H', 1, 'yobs', zeros(1, n4));
for i = 1:res.nsim
    d = struct('A', reshape(res.draws.A(i,:,1), k4, n4), 'l_T', res.draws.l(i,:,1)', ...
        'h_T', res.draws.h(i,:,1)', 'Q', tiny*eye(n4*k4), 'S', tiny*eye(6), ...
        'sigh2', tiny*ones(n4, 1));
    [~, ~, lja, sda] = bvar.forecast.simulate('tvpsv', d, c1);
    [~, ~, ljb, sdb] = bvar.forecast.simulate('gauss', struct('A', d.A, ...
        'Sig', reshape(res.draws.Sig(i,:,:,1), n4, n4)), c1);
    assert(abs(lja - ljb) < 1e-8 && max(abs(sda - sdb)) < 1e-9, ...
        'tvpsv: l_T and h_T must be read in the layout of bvar.models.tvpvar_sv');
end

%% ---- 6. argument checks ----
bad = { @() bvar.forecast.simulate('zzz', struct('A', A, 'Sig', Sig), cfg), 'badSpec'; ...
        @() bvar.forecast.simulate('gauss', struct('A', A(1:end-1,:), 'Sig', Sig), cfg), 'badDims'; ...
        @() bvar.forecast.simulate('gauss', struct('A', A, 'Sig', Sig), ...
            struct('ylag', ylag', 'H', 2)), 'badLags'; ...
        @() bvar.forecast.simulate('tvpsv', struct('A', A, 'l_T', l_T, 'h_T', h_T, ...
            'Q', Q, 'S', S), cfg), 'badDraw'; ...
        @() bvar.forecast.simulate('tvpsv', struct('A', A, 'l_T', l_T, 'h_T', h_T, ...
            'Q', Q(2:end,2:end), 'S', S, 'sigh2', sigh2), cfg), 'badDraw'};
for ib = 1:size(bad, 1)
    try
        bad{ib,1}();
        error('call %d should have errored (%s)', ib, bad{ib,2});
    catch err
        assert(strcmp(err.identifier, ['bvar:forecast:simulate:' bad{ib,2}]), ...
            'call %d gave %s, expected %s', ib, err.identifier, bad{ib,2});
    end
end
end
