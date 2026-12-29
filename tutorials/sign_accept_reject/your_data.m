%% your_data - identify shocks by sign and ranking restrictions in a VAR on your own data
%
% Set the file, the columns, the restrictions and the settings below, then run the script. The
% VAR is estimated under the natural conjugate prior with the shrinkage chosen by the marginal
% likelihood (bvar.models.var_ncp). The restrictions hold on impact and are imposed by a variant
% of the accept-reject algorithm of Rubio-Ramirez, Waggoner and Zha (2010): each candidate pairs
% a new posterior draw with a new rotation (bvar.structural.qr_sign) and is kept when column i of
% its impact matrix satisfies the restrictions of shock i (bvar.structural.sign_restrict). The
% script prints the acceptance rate, the responses to one shock and its variance shares, plots the
% responses with 90 percent credible bands, and writes the responses to every identified shock
% to outdir.
%
% The defaults are the tutorial's VAR on its data, with 100 accepted draws. The acceptance rate
% falls quickly as restrictions are added, and the search stops after maxcand candidates. Give
% cols as column names, read with readtable. The selected columns must have no missing values
% inside the sample; rows missing at either end are dropped.

tdir = fileparts(mfilename('fullpath'));
repo = fileparts(fileparts(tdir));
run(fullfile(repo, 'setup.m'))

%% ---- settings ----
file    = fullfile(tdir, 'financial_Q.csv');
cols    = ["GDPC1" "GDPDEF" "TB3MS" "GPDIC1" "SP500" "BAAFFM"];
label   = ["GDP" "deflator" "bill rate" "investment" "real S&P 500" "spread"];
shock   = ["supply" "demand" "monetary" "investment" "financial"];
S       = [ 1 -1 NaN NaN  1 NaN;         % one row per shock, one entry per column: the sign of
            1  1   1 NaN NaN NaN;        % its impact response, +1 or -1, or NaN for free
            1  1  -1 NaN NaN NaN;
            1  1   1 NaN  -1 NaN;
            1  1   1 NaN   1 NaN]';      % transposed: S has one column per shock
Rineq   = [-1 0 0 1 0 0; 1 0 0 -1 0 0; 1 0 0 -1 0 0];   % ranking restrictions: row j times the
Ridx    = [2; 4; 5];     % impact column of shock Ridx(j) must be negative; [] for none
plotshock = 5;           % the shock whose responses are printed and plotted
datecol = "Date";        % the column holding the dates; "" to skip
lev     = 1:6;           % columns in levels: prior mean one on the own first lag
p       = 5;             % lags
horizon = 21;            % horizons plotted and written, counting the impact period
vhor    = [1 5 20];      % horizons of the variance shares
nacc    = 100;           % accepted draws
maxcand = 2e7;           % the search stops after this many candidates
seed    = 1;
outdir  = tempdir;       % where the report goes; '' for none

%% ---- data ----
raw = readtable(file, 'VariableNamingRule', 'preserve');
sel = raw{:, cols};
keep = all(isfinite(sel), 2);
assert(any(keep), 'every row of the selected columns has a missing value');
lo = find(keep, 1);  hi = find(keep, 1, 'last');
assert(all(keep(lo:hi)), 'the selected columns have missing values inside the sample');
data = sel(lo:hi, :);
[nobs, n] = size(data);
m = numel(shock);
assert(numel(label) == n && isequal(size(S), [n m]), ...
    'label needs one entry per column and S one row per column and one column per shock');
assert(all(isnan(S) | abs(S) == 1, 'all'), ['the entries of S must be 1, -1 or NaN; a zero ' ...
    'does not impose a zero restriction']);
if isempty(Ridx), Rineq = zeros(0, n); end   % no ranking restrictions
assert(size(Rineq, 2) == n && size(Rineq, 1) == numel(Ridx) && all(ismember(Ridx, 1:m)), ...
    'Rineq needs one row per entry of Ridx and one entry per column');
assert(ismember(plotshock, 1:m), 'plotshock must index a shock');
n0 = max(p, 4);                          % rows used as initial values
assert(nobs > n0 + 1 + n*p, 'the sample is too short for %d lags', p);
if strlength(datecol) > 0 && isdatetime(raw{:, datecol})
    dates = raw{lo:hi, datecol};
    fprintf('\n%d variables, %d observations (%s to %s), %d lags\n', n, nobs, ...
        string(dates(1), 'yyyy-MM'), string(dates(end), 'yyyy-MM'), p);
else
    fprintf('\n%d variables, %d observations, %d lags\n', n, nobs, p);
end

%% ---- the accept-reject algorithm ----
k = 1 + n*p;
r0 = bvar.models.var_ncp(data(1:n0, :), data(n0+1:end, :), p, 'lev', lev, 'nsim', 0);
fprintf('shrinkage c1 = %.4f, log marginal likelihood %.2f\n', r0.c1, r0.lml);
rng(seed, 'twister');
Aacc = zeros(nacc, k*n); Lacc = zeros(n, n, nacc);
na = 0; ncand = 0;
while na < nacc && ncand < maxcand
    res = bvar.models.var_ncp(data(1:n0, :), data(n0+1:end, :), p, 'lev', lev, 'c1', r0.c1, ...
        'nsim', 20000);
    for r = 1:20000
        ncand = ncand + 1;
        [Q, ~] = bvar.structural.qr_sign(randn(n));
        [ok, L] = bvar.structural.sign_restrict(chol(reshape(res.Sig(r, :, :), n, n), ...
            'lower')*Q, S, Rineq, Ridx);
        if ok
            na = na + 1; Aacc(na, :) = res.A(r, :); Lacc(:, :, na) = L;
            if na == nacc, break; end
        end
        if ncand == maxcand, break; end
    end
end
assert(na == nacc, ['%d of %d candidates satisfied the restrictions; loosen them or raise ' ...
    'maxcand'], na, ncand);
fprintf('accepted %d of %d candidates, a rate of %.2e\n', na, ncand, na/ncand);

%% ---- responses and variance shares ----
Hf = max([horizon vhor]);
irf = zeros(n, n, Hf, nacc);
for r = 1:nacc
    A = reshape(Aacc(r, :), k, n);
    irf(:, :, :, r) = bvar.structural.irf_redu(A(2:end, :), Lacc(:, :, r), Hf, n);
end
share = bvar.structural.fevd(irf);
q = quantile(irf(:, 1:m, 1:horizon, :), [.05 .5 .95], 4);   % n x m x horizon x 3
sq = median(reshape(share(:, plotshock, vhor, :), n, numel(vhor), nacc), 3);

hp = unique([0 4 8 horizon-1]);
hp = hp(hp < horizon);
fprintf('\nresponses to a one-standard-deviation %s shock, posterior median\n', shock(plotshock));
fprintf('  %-20s', 'variable'); fprintf('%10s', "h = " + hp); fprintf('\n');
for i = 1:n
    fprintf('  %-20.20s', label(i)); fprintf('%10.3f', q(i, plotshock, hp+1, 2)); fprintf('\n');
end
fprintf(['\nshare of the forecast error variance due to the %s shock, posterior median, ' ...
    'percent\n'], shock(plotshock));
fprintf('  %-20s', 'variable'); fprintf('%10s', vhor + " ahead"); fprintf('\n');
for i = 1:n
    fprintf('  %-20.20s', label(i)); fprintf('%10.1f', 100*sq(i, :)); fprintf('\n');
end

fig = figure('Position', [100 100 1000 280*ceil(n/3)]);
tiledlayout(ceil(n/3), min(n, 3), 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:n
    nexttile; hold on
    hb = bvar.util.shaded_band((0:horizon-1)', squeeze(q(i, plotshock, :, 1)), ...
        squeeze(q(i, plotshock, :, 3)));
    hm = plot(0:horizon-1, squeeze(q(i, plotshock, :, 2)), 'k', 'LineWidth', 1.2);
    yline(0, 'k:');
    hold off; box off; xlim([0 horizon-1]); title(label(i));
end
lg = legend([hb hm], {'90 percent credible band', 'posterior median'}, 'Orientation', 'horizontal');
lg.Layout.Tile = 'south';

%% ---- the report ----
if ~isempty(outdir)
    [ii, jj, hh] = ndgrid(1:n, 1:m, 1:horizon);
    T1 = table(shock(jj(:))', cols(ii(:))', hh(:) - 1, reshape(q(:, :, :, 1), [], 1), ...
        reshape(q(:, :, :, 2), [], 1), reshape(q(:, :, :, 3), [], 1), 'VariableNames', ...
        {'shock', 'variable', 'horizon', 'p5', 'median', 'p95'});
    meta = struct('file', file, 'columns', cols, 'shocks', shock, 'S', S, 'Rineq', Rineq, ...
        'Ridx', Ridx, 'lev', lev, 'p', p, 'T', nobs - n0, 'c1', r0.c1, 'log_ml', r0.lml, ...
        'nacc', nacc, 'candidates', ncand, 'seed', seed);
    bvar.util.report('sign_accept_reject', T1, meta, outdir);
end
