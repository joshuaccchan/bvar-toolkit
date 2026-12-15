%% your_data - identify one shock recursively in a VAR on your own data
%
% Set the file, the columns and the settings below, then run the script. The columns enter the
% VAR in the order given, and the shock to column `shock` is identified recursively: the columns
% before it do not respond to the shock within the period, and the columns after it can. The
% order within each of these two groups does not change the responses to the shock. The VAR is
% estimated under the natural conjugate prior with the shrinkage chosen by the marginal likelihood
% (bvar.models.var_ncp). The script prints the shrinkage, the responses and the variance shares,
% plots the responses with 90 percent credible bands, and writes the responses, the variance
% shares and the historical decomposition of one column to outdir.
%
% The defaults are the tutorial's VAR on its data, with fewer draws. Give cols as column names,
% read with readtable. The columns enter the VAR as they are in the file: the script does not
% transform them. The selected columns must have no missing values inside the sample; rows missing
% at either end are dropped.

tdir = fileparts(mfilename('fullpath'));
repo = fileparts(fileparts(tdir));
run(fullfile(repo, 'setup.m'))

%% ---- settings ----
file    = fullfile(tdir, 'ebp_Q.csv');
cols    = ["PCECC96" "A008RA3Q086SBEA" "GDPC1" "GDPDEF" "EBP" "SP500" "GS10" "FEDFUNDS"];
label   = ["consumption" "investment" "GDP" "inflation" "premium" "excess return" ...
           "10-year yield" "funds rate"];
shock   = 5;             % the column whose shock is identified: a rise in this column
datecol = "Date";        % the column holding the dates; "" to skip
lev     = [5 7 8];       % columns in levels: prior mean one on the own first lag
cum     = [1 2 3 6];     % columns in growth rates, whose responses are cumulated into levels
cumdiv  = 4;             % the cumulated responses are divided by cumdiv: 4 for quarterly growth
                         % at an annual rate, 12 for monthly, 1 for growth that is not annualized
p       = 2;             % lags
horizon = 21;            % horizons plotted and written, counting the impact period
vhor    = [4 8 20];      % horizons of the variance shares
nsim    = 2000;          % posterior draws
hdvar   = 3;             % the column whose historical decomposition is written; 0 for none
nhd     = 200;           % draws used for the historical decomposition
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
assert(numel(label) == n, 'label needs one entry per column');
assert(isscalar(shock) && ismember(shock, 1:n), 'shock must index a column');
n0 = max(p, 4);                          % rows used as initial values
assert(nobs > n0 + 1 + n*p, 'the sample is too short for %d lags', p);
dates = [];
if strlength(datecol) > 0 && isdatetime(raw{:, datecol})
    dates = raw{lo:hi, datecol};
    fprintf('\n%d variables, %d observations (%s to %s), %d lags\n', n, nobs, ...
        string(dates(1), 'yyyy-MM'), string(dates(end), 'yyyy-MM'), p);
else
    fprintf('\n%d variables, %d observations, %d lags\n', n, nobs, p);
end

%% ---- estimation and responses ----
rng(seed, 'twister');
res = bvar.models.var_ncp(data(1:n0, :), data(n0+1:end, :), p, 'lev', lev, 'nsim', nsim);
fprintf('shrinkage c1 = %.4f, log marginal likelihood %.2f\n', res.c1, res.lml);
k = 1 + n*p;
Hf = max([horizon vhor]);
irf = zeros(n, n, Hf, nsim);
for r = 1:nsim
    A = reshape(res.A(r, :), k, n);
    L = chol(squeeze(res.Sig(r, :, :)), 'lower');
    irf(:, :, :, r) = bvar.structural.irf_redu(A(2:end, :), L, Hf, n);
end
lvl = irf;
lvl(cum, :, :, :) = cumsum(irf(cum, :, :, :), 3)/cumdiv;
share = bvar.structural.fevd(lvl);
q = quantile(reshape(lvl(:, shock, 1:horizon, :), n, horizon, nsim), [.05 .5 .95], 3);
sq = quantile(reshape(share(:, shock, vhor, :), n, numel(vhor), nsim), [.05 .5 .95], 3);

hp = unique([0 4 8 horizon-1]);
hp = hp(hp < horizon);
fprintf('\nresponses to a one-standard-deviation shock to %s, posterior median\n', label(shock));
fprintf('  %-20s', 'variable'); fprintf('%10s', "h = " + hp); fprintf('\n');
for i = 1:n
    fprintf('  %-20.20s', label(i)); fprintf('%10.3f', q(i, hp+1, 2)); fprintf('\n');
end
fprintf('\nshare of the forecast error variance due to the shock, posterior median, percent\n');
fprintf('  %-20s', 'variable'); fprintf('%10s', vhor + " ahead"); fprintf('\n');
for i = 1:n
    fprintf('  %-20.20s', label(i)); fprintf('%10.1f', 100*sq(i, :, 2)); fprintf('\n');
end

fig = figure('Position', [100 100 1100 280*ceil(n/4)]);
tiledlayout(ceil(n/4), min(n, 4), 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:n
    nexttile; hold on
    hb = bvar.util.shaded_band((0:horizon-1)', q(i, :, 1), q(i, :, 3));
    hm = plot(0:horizon-1, q(i, :, 2), 'k', 'LineWidth', 1.2);
    yline(0, 'k:');
    hold off; box off; xlim([0 horizon-1]); title(label(i));
end
lg = legend([hb hm], {'90 percent credible band', 'posterior median'}, 'Orientation', 'horizontal');
lg.Layout.Tile = 'south';

%% ---- historical decomposition ----
if hdvar > 0
    Yh = data(n0-p+1:end, :);            % the first p rows are the initial values
    T = nobs - n0;
    C = zeros(T, nhd); base = zeros(T, nhd);
    for r = 1:nhd
        A = reshape(res.A(r, :), k, n);
        L = chol(squeeze(res.Sig(r, :, :)), 'lower');
        [contrib, b] = bvar.structural.hist_decomp(Yh, A, L);
        C(:, r) = contrib(:, hdvar, shock); base(:, r) = b(:, hdvar);
    end
    qC = quantile(C, [.05 .5 .95], 2);
    fprintf(['\nlast period: %s is %.2f; its base path is %.2f and the part due to the shock ' ...
        '%.2f\n'], label(hdvar), data(end, hdvar), median(base(end, :)), qC(end, 2));
end

%% ---- the report ----
if ~isempty(outdir)
    [ii, hh] = ndgrid(1:n, 1:horizon);
    T1 = table(cols(ii(:))', hh(:) - 1, reshape(q(:, :, 1), [], 1), reshape(q(:, :, 2), [], 1), ...
        reshape(q(:, :, 3), [], 1), 'VariableNames', ...
        {'variable', 'horizon', 'p5', 'median', 'p95'});
    [iv, vv] = ndgrid(1:n, 1:numel(vhor));
    T3 = table(cols(iv(:))', reshape(vhor(vv), [], 1), 100*reshape(sq(:, :, 1), [], 1), ...
        100*reshape(sq(:, :, 2), [], 1), 100*reshape(sq(:, :, 3), [], 1), 'VariableNames', ...
        {'variable', 'horizon', 'p5', 'median', 'p95'});      % variance shares, percent
    tbl = struct('irf', T1, 'fevd', T3);
    if hdvar > 0
        T2 = array2table([data(n0+1:end, hdvar), median(base, 2), qC], 'VariableNames', ...
            [cols(hdvar), "base", "shock_p5", "shock_median", "shock_p95"]);
        if ~isempty(dates)
            T2 = addvars(T2, dates(n0+1:end), 'Before', 1, 'NewVariableNames', 'date');
        end
        tbl.hd = T2;
    end
    meta = struct('file', file, 'columns', cols, 'shock', cols(shock), 'lev', lev, 'p', p, ...
        'T', nobs - n0, 'c1', res.c1, 'log_ml', res.lml, 'nsim', nsim, 'nhd', nhd, 'seed', seed);
    bvar.util.report('recursive_identification', tbl, meta, outdir);
end
