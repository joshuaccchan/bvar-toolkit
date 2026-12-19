% bvar.forecast.evaluate - recursive out-of-sample evaluation of reduced-form VARs. At each
% forecast origin every model is estimated on the data to that date, and its forecasts are
% scored against the realized values by RMSFE and by the log predictive likelihood. Written for
% this toolkit.
%
%   out = bvar.forecast.evaluate(Y0, Y, p, models, first, H)
%   out = bvar.forecast.evaluate(Y0, Y, p, {'ncp', 'csv', {'tvpsv', 'kQ', .02}}, 81, [1 4], ...
%             'nsim', 5000, 'burnin', 2000, 'seed', 1)
%
%   Y0     : presample, at least max(p, 4) rows, same columns as Y
%   Y      : T x n sample; the origins and the realized values are rows of Y
%   p      : lag length
%   models : cell array whose elements are model names, cells {name, option, value, ...} that
%            pass the options to the model's function, or function handles
%              'ncp'   : bvar.models.var_ncp, forecast by bvar.forecast.simulate with 'gauss'
%              'inw'   : bvar.models.var_inw, forecast with 'gauss'
%              'csv'   : bvar.models.var_csv, forecast with 'csv'
%              'sv'    : bvar.models.var_sv in its order-invariant form, forecast with 'oisv'
%              'tvpsv' : bvar.models.tvpvar_sv, forecast with 'tvpsv'
%            A handle is called as [spec, D] = f(Y0, Yt, p, nsim, burnin), with Yt the rows of
%            Y to the origin. It returns a spec of bvar.forecast.simulate and a struct array D
%            of draws in the layout that spec reads.
%   first  : the first origin, a row of Y; the origins are first, ..., T - 1
%   H      : the horizons scored, such as [1 4]; the forecasts run to max(H)
%
%   'nsim'    : draws per model and origin, default 5000
%   'burnin'  : draws discarded first, default 1000; 'ncp' draws independently and has none
%   'seed'    : if given, rng(seed + i, 'twister') is set before each model at the i-th origin
%   'verbose' : true prints one line per origin; default false
%
%   out.point  : no x n x nh x nm posterior mean forecasts, with no the number of origins,
%                nh = numel(H) and nm the number of models; NaN where the target lies beyond T
%   out.lden   : no x n x nh x nm log predictive likelihood of each variable
%   out.ljoint : no x nh x nm log predictive likelihood of all n variables jointly
%   out.actual : no x n x nh realized values, NaN beyond T
%   out.rmsfe  : n x nh x nm root mean squared forecast errors over the origins scored
%   out.alpl   : (n + 1) x nh x nm average log predictive likelihoods over the same origins,
%                the joint one in row n + 1
%   plus the settings: origins (no x 1), H, models (the names, or the text of each handle),
%   nsim, burnin, seed, p
%
% At origin t each model is estimated on Y0 and Y(1:t, :), and bvar.forecast.simulate forecasts
% every draw along one simulated path. The point forecast is the mean over draws, and the log
% predictive likelihood is the log of the density averaged over draws. A model cell cannot pass
% the options that index rows of Y ('omit', 'tkeep'). Nor can it pass those that this
% function sets: 'nsim', 'burnin', 'seed', 'draws' and, for 'sv', 'model'. The draws are not
% restricted to the stationary region.
%
% See:
% Chan, J.C.C. (2027). Bayesian Macroeconometrics: Methods and Applications. Chapman &
% Hall/CRC.

function out = evaluate(Y0, Y, p, models, first, H, varargin)
nsim = 5000; burnin = 1000; seed = []; verbose = false;
iv = 1;
while iv <= numel(varargin)
    if iv == numel(varargin)
        error('bvar:forecast:evaluate:badOption', 'option ''%s'' has no value', ...
            char(string(varargin{iv})));
    end
    switch lower(char(string(varargin{iv})))
        case 'nsim',    nsim = varargin{iv+1};
        case 'burnin',  burnin = varargin{iv+1};
        case 'seed',    seed = varargin{iv+1};
        case 'verbose', verbose = varargin{iv+1};
        otherwise, error('bvar:forecast:evaluate:badOption', 'unknown option ''%s''', ...
                char(string(varargin{iv})));
    end
    iv = iv + 2;
end

[T, n] = size(Y);
iscount = @(x, lo) isnumeric(x) && isscalar(x) && isfinite(x) && x >= lo && x == fix(x);
if ~iscount(p, 1) || size(Y0, 2) ~= n || size(Y0, 1) < p
    error('bvar:forecast:evaluate:badData', ...
        'p must be a positive integer and Y0 must have the columns of Y and at least p rows');
end
if ~iscount(first, 1) || first > T - 1 || isempty(H) ...
        || ~all(arrayfun(@(h) iscount(h, 1), H(:))) || ~iscount(nsim, 1) ...
        || ~iscount(burnin, 0) || ~(isempty(seed) || iscount(seed, 0)) ...
        || ~(isscalar(verbose) && (islogical(verbose) || isnumeric(verbose)))
    error('bvar:forecast:evaluate:badOption', ['first must be a row of Y before the last, the ' ...
        'horizons and nsim positive integers, burnin and seed nonnegative integers and ' ...
        'verbose true or false']);
end
if ~iscell(models), models = {models}; end
nm = numel(models);
label = strings(1, nm);
for im = 1:nm, label(im) = parse_model(models{im}); end

H = H(:)';  nh = numel(H);  Hmax = max(H);
Z = [Y0; Y];  n0 = size(Y0, 1);
origins = (first:T-1)';  no = numel(origins);
point = nan(no, n, nh, nm);  lden = nan(no, n, nh, nm);  ljoint = nan(no, nh, nm);
actual = nan(no, n, nh);
for io = 1:no
    t = origins(io);  t0 = tic;
    for ih = 1:nh
        if t + H(ih) <= T, actual(io,:,ih) = Y(t+H(ih), :); end
    end
    cfg = struct('ylag', Z(n0+t:-1:n0+t-p+1, :)', 'H', Hmax, 'yobs', Y(t+1:min(t+Hmax, T), :));
    for im = 1:nm
        if ~isempty(seed), rng(seed + io, 'twister'); end
        [spec, nd, getd] = fit(models{im}, Y0, Y(1:t,:), p, nsim, burnin);
        yh = zeros(nd, Hmax, n);  ld = zeros(nd, Hmax, n);  lj = zeros(nd, Hmax);
        for d = 1:nd
            [y1, l1, j1] = bvar.forecast.simulate(spec, getd(d), cfg);
            yh(d,:,:) = y1;  ld(d,:,:) = l1;  lj(d,:) = j1';
        end
        for ih = 1:nh
            h = H(ih);
            if t + h > T, continue; end
            point(io,:,ih,im) = mean(yh(:,h,:), 1);
            lden(io,:,ih,im) = bvar.util.logsumexp(ld(:,h,:)) - log(nd);
            ljoint(io,ih,im) = bvar.util.logsumexp(lj(:,h)) - log(nd);
        end
    end
    if verbose
        fprintf('origin %d of %d (row %d of Y): %.1f seconds\n', io, no, t, toc(t0));
    end
end

rmsfe = nan(n, nh, nm);  alpl = nan(n + 1, nh, nm);
for ih = 1:nh
    ok = ~isnan(actual(:,1,ih));
    for im = 1:nm
        e = point(ok,:,ih,im) - actual(ok,:,ih);
        rmsfe(:,ih,im) = sqrt(mean(e.^2, 1))';
        alpl(:,ih,im) = [mean(lden(ok,:,ih,im), 1)'; mean(ljoint(ok,ih,im))];
    end
end
out = struct('point', point, 'lden', lden, 'ljoint', ljoint, 'actual', actual, ...
    'rmsfe', rmsfe, 'alpl', alpl, 'origins', origins, 'H', H, 'models', label, ...
    'nsim', nsim, 'burnin', burnin, 'seed', seed, 'p', p);
end

% -------------------------------------------------------------------------
function [label, name, opts] = parse_model(mdl)
% the label, the name and the options of one element of models, checked
if isa(mdl, 'function_handle')
    label = string(func2str(mdl));  name = '';  opts = {};
    return
end
if iscell(mdl) && ~isempty(mdl)
    name = mdl{1};  opts = mdl(2:end);
else
    name = mdl;  opts = {};
end
names = {'ncp', 'inw', 'csv', 'sv', 'tvpsv'};
if ~((ischar(name) && isrow(name)) || (isstring(name) && isscalar(name))) ...
        || ~ismember(lower(char(name)), names)
    error('bvar:forecast:evaluate:badModel', ['each model must be one of ''ncp'', ''inw'', ' ...
        '''csv'', ''sv'' and ''tvpsv'', a cell {name, option, value, ...} or a function handle']);
end
name = lower(char(name));  label = string(name);
keys = cellfun(@(x) lower(char(string(x))), opts(1:2:end), 'UniformOutput', false);
held = {'nsim', 'burnin', 'seed', 'draws', 'omit', 'tkeep'};
if strcmp(name, 'sv'), held = [held, {'model'}]; end
if mod(numel(opts), 2) == 1 || any(ismember(keys, held))
    error('bvar:forecast:evaluate:badModel', ['the options of model ''%s'' must come in ' ...
        'pairs and must not include %s'], name, strjoin(held, ', '));
end
end

% -------------------------------------------------------------------------
function [spec, nd, getd] = fit(mdl, Y0, Y, p, nsim, burnin)
% estimate one model on Y and return its spec of bvar.forecast.simulate, the number of draws
% and a function that returns draw d in the layout that spec reads
n = size(Y, 2);  k = n*p + 1;
if isa(mdl, 'function_handle')
    [spec, D] = mdl(Y0, Y, p, nsim, burnin);
    nd = numel(D);
    if ~isstruct(D) || nd < 1
        error('bvar:forecast:evaluate:badModel', ...
            '%s must return a spec and a nonempty struct array of draws', func2str(mdl));
    end
    getd = @(d) D(d);
    return
end
[~, name, opts] = parse_model(mdl);
nd = nsim;
switch name
    case {'ncp', 'inw'}
        if strcmp(name, 'ncp')
            r = bvar.models.var_ncp(Y0, Y, p, 'nsim', nsim, opts{:});
        else
            r = bvar.models.var_inw(Y0, Y, p, 'nsim', nsim, 'burnin', burnin, opts{:});
        end
        spec = 'gauss';
        getd = @(d) struct('A', reshape(r.A(d,:), k, n), 'Sig', reshape(r.Sig(d,:,:), n, n));
    case 'csv'
        r = bvar.models.var_csv(Y0, Y, p, 'nsim', nsim, 'burnin', burnin, 'draws', true, opts{:});
        dr = r.draws;  spec = 'csv';
        getd = @(d) struct('A', reshape(dr.A(d,:), k, n), 'Sig', reshape(dr.Sig(d,:), n, n), ...
            'h_T', dr.h(d,end), 'phi', dr.phi(d), 'sigh2', dr.sigh2(d));
    case 'sv'
        r = bvar.models.var_sv(Y0, Y, p, 'model', 'OI', 'nsim', nsim, 'burnin', burnin, ...
            'draws', true, opts{:});
        dr = r.draws;  spec = 'oisv';
        getd = @(d) struct('A', reshape(dr.A(d,:), k, n), ...
            'impact', reshape(dr.impact(d,:), n, n), 'h_T', dr.h_T(d,:), 'phi', dr.phi(d,:), ...
            'sig2', dr.sig2(d,:));
    case 'tvpsv'
        r = bvar.models.tvpvar_sv(Y0, Y, p, 'nsim', nsim, 'burnin', burnin, 'draws', true, ...
            opts{:});
        dr = r.draws;  spec = 'tvpsv';  m = n*(n-1)/2;
        getd = @(d) struct('A', reshape(dr.A(d,:,1), k, n), 'l_T', dr.l(d,:,1)', ...
            'h_T', dr.h(d,:,1)', 'Q', reshape(dr.Q(d,:,:), n*k, n*k), ...
            'S', reshape(dr.S(d,:,:), m, m), 'sigh2', dr.sigh2(d,:));
end
end
