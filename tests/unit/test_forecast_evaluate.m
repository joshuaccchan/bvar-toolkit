function test_forecast_evaluate
% bvar.forecast.evaluate must reproduce, draw for draw, the evaluation loop of
% tutorials/forecasting/your_data.m, run from a patched copy, with the tutorial's
% homoskedastic sampler passed as a function handle; must give for 'ncp', 'inw' and
% 'tvpsv' the forecasts of an explicit loop over the draws of the model functions;
% must build its tables from its own forecasts; and must check its arguments.
root = getappdata(0, 'bvar_repo_root');
tut = fullfile(root, 'tutorials', 'forecasting');

%% ---- 1. the loop of your_data.m, from a patched copy ----
tmp = tempname;  mkdir(tmp);
ctmp = onCleanup(@() rmdir(tmp, 's'));
txt = fileread(fullfile(tut, 'your_data.m'));
txt = patch_once(txt, 'tdir = fileparts(mfilename(''fullpath''));', ...
    sprintf('tdir = ''%s'';', tut), 'tdir');
txt = patch_once(txt, 'run(fullfile(repo, ''setup.m''))', ...
    '% [setup removed by test_forecast_evaluate]', 'setup');
txt = patch_once(txt, 'nfirst  = 24;', 'nfirst  = 6;', 'nfirst');
txt = patch_once(txt, 'nsim    = 1000;', 'nsim    = 30;', 'nsim');
txt = patch_once(txt, 'burnin  = 200;', 'burnin  = 10;', 'burnin');
i1 = strfind(txt, '%% ---- the comparison ----');
i2 = strfind(txt, [newline '%% ----------------']);
assert(isscalar(i1) && isscalar(i2), ...
    'expected one comparison section and one local-function separator');
txt = [txt(1:i1-1) txt(i2+1:end)];          % keep the loop and keepscores only
fid = fopen(fullfile(tmp, 'your_data_eval.m'), 'w');  fwrite(fid, txt);  fclose(fid);
L = run_tutorial(tmp);

out = bvar.forecast.evaluate(L.data(1:L.n0,:), L.data(L.n0+1:end,:), L.p, ...
    {@tutorial_hom, 'csv', 'sv'}, L.origins(1) - L.n0, L.hs, ...
    'nsim', L.nsim, 'burnin', L.burnin, 'seed', L.seed);
assert(isequaln(out.point, L.point), 'the point forecasts differ from your_data.m');
assert(isequaln(out.ljoint, L.ljnt), 'the joint log scores differ from your_data.m');
assert(isequaln(out.actual, L.actual), 'the realized values differ from your_data.m');
assert(isequal(L.hs, [1 4]) && numel(out.origins) == 6 && all(isfinite(L.ljnt(:,1,:)), 'all') ...
    && all(isfinite(L.ljnt(1:3,2,:)), 'all'), ...
    'the comparison with your_data.m must score both horizons');

%% ---- 2. 'ncp', 'inw' and 'tvpsv' against an explicit loop over the draws ----
rng(20261219, 'twister');
n = 3;  p = 2;  k = n*p + 1;  m = n*(n-1)/2;
A = [0.2 -0.1 0.05; 0.5 0.1 0; 0.1 0.4 0.1; 0 0.2 0.5; 0.1 0 0; 0 0.1 0; 0 0 0.1];
Yall = bvar.util.simulate_var(A, .25*eye(n) + .05, 44, zeros(p, n));
Y0 = Yall(1:4,:);  Y = Yall(5:end,:);  T = size(Y, 1);
first = T - 2;  Hs = [1 2];  ns = 20;  nb = 5;  sd = 11;
mods = {{'ncp', 'c1', .04}, 'inw', {'tvpsv', 'kQ', .02}};
out = bvar.forecast.evaluate(Y0, Y, p, mods, first, Hs, 'nsim', ns, 'burnin', nb, 'seed', sd);
assert(isequal(out.origins, [T-2; T-1]) && isequal(out.models, ["ncp" "inw" "tvpsv"]), ...
    'the origins or the model labels are wrong');
for io = 1:2
    t = first + io - 1;
    Z = [Y0; Y(1:t,:)];
    cfg = struct('ylag', [Z(end,:); Z(end-1,:)]', 'H', 2, 'yobs', Y(t+1:min(t+2, T),:));
    for im = 1:3
        rng(sd + io, 'twister');
        switch im
            case 1
                r = bvar.models.var_ncp(Y0, Y(1:t,:), p, 'c1', .04, 'nsim', ns);
            case 2
                r = bvar.models.var_inw(Y0, Y(1:t,:), p, 'nsim', ns, 'burnin', nb);
            case 3
                r = bvar.models.tvpvar_sv(Y0, Y(1:t,:), p, 'kQ', .02, 'nsim', ns, ...
                    'burnin', nb, 'draws', true);
        end
        yh = zeros(ns, 2, n);  ld = zeros(ns, 2, n);  lj = zeros(ns, 2);
        for d = 1:ns
            if im < 3
                [y1, l1, j1] = bvar.forecast.simulate('gauss', struct('A', ...
                    reshape(r.A(d,:), k, n), 'Sig', squeeze(r.Sig(d,:,:))), cfg);
            else
                g = r.draws;
                dr = struct('A', reshape(g.A(d,:), k, n), 'l_T', g.l(d,:)', 'h_T', g.h(d,:)', ...
                    'Q', squeeze(g.Q(d,:,:)), 'S', reshape(g.S(d,:,:), m, m), ...
                    'sigh2', g.sigh2(d,:)');
                [y1, l1, j1] = bvar.forecast.simulate('tvpsv', dr, cfg);
            end
            yh(d,:,:) = y1;  ld(d,:,:) = l1;  lj(d,:) = j1;
        end
        for h = 1:2
            if t + h > T
                assert(all(isnan(out.point(io,:,h,im))) && isnan(out.ljoint(io,h,im)) ...
                    && all(isnan(out.actual(io,:,h))), 'a target beyond T must be NaN');
                continue
            end
            c = max(lj(:,h));
            assert(isequal(out.actual(io,:,h), Y(t+h,:)), 'the realized value is wrong');
            assert(max(abs(out.point(io,:,h,im) - squeeze(mean(yh(:,h,:), 1))')) < 1e-13 ...
                && abs(out.ljoint(io,h,im) - (c + log(mean(exp(lj(:,h) - c))))) < 1e-10, ...
                '%s: the forecasts differ from the loop over its draws', out.models(im));
            for i = 1:n
                c = max(ld(:,h,i));
                assert(abs(out.lden(io,i,h,im) - (c + log(mean(exp(ld(:,h,i) - c))))) < 1e-10, ...
                    '%s: the log score of variable %d differs', out.models(im), i);
            end
        end
    end
end

%% ---- 3. the tables come from the forecasts above ----
for h = 1:2
    ok = (first:T-1)' + h <= T;
    for im = 1:3
        e = out.point(ok,:,h,im) - out.actual(ok,:,h);
        want = [mean(out.lden(ok,:,h,im), 1)'; mean(out.ljoint(ok,h,im))];
        assert(max(abs(out.rmsfe(:,h,im) - sqrt(mean(e.^2, 1))')) < 1e-14 ...
            && max(abs(out.alpl(:,h,im) - want)) < 1e-12, 'the tables are wrong');
    end
end

%% ---- 4. argument checks ----
ok3 = {Y0, Y, p};
bad = { @() bvar.forecast.evaluate(ok3{:}, {'zzz'}, first, 1), 'badModel'; ...
        @() bvar.forecast.evaluate(ok3{:}, {{'csv', 'nsim', 10}}, first, 1), 'badModel'; ...
        @() bvar.forecast.evaluate(ok3{:}, {{'sv', 'model', 'CS'}}, first, 1), 'badModel'; ...
        @() bvar.forecast.evaluate(ok3{:}, {{'ncp', 'c1'}}, first, 1), 'badModel'; ...
        @() bvar.forecast.evaluate(ok3{:}, {@(varargin) deal('gauss', struct([]))}, first, 1), ...
            'badModel'; ...
        @() bvar.forecast.evaluate(ok3{:}, {'ncp'}, T, 1), 'badOption'; ...
        @() bvar.forecast.evaluate(ok3{:}, {'ncp'}, first, 0), 'badOption'; ...
        @() bvar.forecast.evaluate(ok3{:}, {'ncp'}, first, 1, 'zzz', 1), 'badOption'; ...
        @() bvar.forecast.evaluate(Y0(:,1:2), Y, p, {'ncp'}, first, 1), 'badData'};
for ib = 1:size(bad, 1)
    try
        bad{ib,1}();
        error('call %d should have errored (%s)', ib, bad{ib,2});
    catch err
        assert(strcmp(err.identifier, ['bvar:forecast:evaluate:' bad{ib,2}]), ...
            'call %d gave %s, expected %s', ib, err.identifier, bad{ib,2});
    end
end
end

% -------------------------------------------------------------------------
function [spec, D] = tutorial_hom(Y0, Y, p, nsim, ~)
% the homoskedastic block of tutorials/forecasting/your_data.m, as a model for
% evaluate: the natural conjugate posterior, drawn directly
n = size(Y, 2);  k = 1 + n*p;
[~, X] = bvar.util.build_lags([Y0(end-p+1:end,:); Y], p);
T = size(Y,1);
[A0, VA0, nu0, S0] = bvar.priors.niw(p, [.2^2 100], Y0, Y, 'mlvarsv_ncp');
iVA0 = sparse(1:k,1:k,1./VA0);
KA = iVA0 + X'*X;  CKA = chol(KA,'lower');
Ahat = (CKA')\(CKA\(sparse(1:k,1:k,VA0)\A0 + X'*Y));
Shat = S0 + A0'*iVA0*A0 + Y'*Y - Ahat'*KA*Ahat;  Shat = (Shat+Shat')/2;
D = repmat(struct('A', [], 'Sig', []), nsim, 1);
for d = 1:nsim
    Sig = iwishrnd(Shat, nu0 + T);
    A = Ahat + (CKA'\randn(k,n))*chol(Sig,'lower')';
    D(d).A = A;  D(d).Sig = Sig;
end
spec = 'gauss';
end

% -------------------------------------------------------------------------
function L = run_tutorial(tmpdir_)
% Run the patched copy of your_data.m and return its settings and forecasts. Locals
% carry a trailing underscore so the script's own variables cannot clobber them.
data = []; n0 = []; p = []; hs = []; origins = []; nsim = []; burnin = []; seed = [];
point = []; ljnt = []; actual = [];
addpath(tmpdir_);  cp_ = onCleanup(@() rmpath(tmpdir_));
resolved_ = which('your_data_eval');
assert(strncmpi(resolved_, tmpdir_, numel(tmpdir_)), ...
    'your_data_eval must resolve from the tempdir copy, got %s', resolved_);
evalc('your_data_eval');
L = struct('data', data, 'n0', n0, 'p', p, 'hs', hs, 'origins', origins, 'nsim', nsim, ...
    'burnin', burnin, 'seed', seed, 'point', point, 'ljnt', ljnt, 'actual', actual);
end

% -------------------------------------------------------------------------
function txt = patch_once(txt, from, to, what)
n = numel(strfind(txt, from));
assert(n == 1, 'expected exactly one occurrence of %s, found %d', what, n);
txt = strrep(txt, from, to);
end
