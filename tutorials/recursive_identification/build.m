%% build - regenerate the figures and numbers of tutorials/recursive_identification/README.md
%
% The VAR of Gilchrist and Zakrajsek (2012): eight quarterly US series with two lags and a shock to
% the excess bond premium, identified recursively with the premium fifth in the order. The data are
% ebp_Q.csv, 1973Q1 to 2019Q4, whose first four quarters are initial values. The VAR is estimated
% under the natural conjugate prior, with the shrinkage chosen by the marginal likelihood, and the
% historical decomposition uses the same draws. The figures go next to this file and the log to
% tempdir.
%
% Usage, from anywhere:  run tutorials/recursive_identification/build.m

tdir = fileparts(mfilename('fullpath'));
repo = fileparts(fileparts(tdir));
logf = fullfile(tempdir, 'bvar_recursive_identification_build_log.txt');
if exist(logf, 'file'), delete(logf); end
diary(logf);
fprintf('tutorials/recursive_identification/build.m, %s, MATLAB %s\n', ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), version);
t_all = tic;
run(fullfile(repo, 'setup.m'));

%% ---- settings ----
p = 2; H = 21; nsim = 10000; nhd = 2000; seed = 1;
j = 5;                          % the premium, fifth in the recursive order
lev = [5 7 8];                  % the premium and the two interest rates: prior mean one
cum = [1 2 3 6];                % growth rates and the excess return, cumulated into levels
hs = [0 1 2 4 6 8 12 20];       % horizons printed
vh = [4 8 20];                  % horizons of the variance shares
vname = ["consumption" "investment" "GDP" "inflation" "premium" "excess return" ...
    "10-year yield" "funds rate"];
rec = [1973 4 1975 1; 1980 1 1980 3; 1981 3 1982 4; 1990 3 1991 1; 2001 1 2001 4; ...
    2007 4 2009 2];             % NBER peaks and troughs: year and quarter
qdate = @(yq) datetime(yq(1), 3*yq(2) - 2, 1);

%% ---- data ----
d = readtable(fullfile(tdir, 'ebp_Q.csv'));
Y = d{:, 2:9};
n = 8; k = 1 + n*p; n0 = 4;     % four initial quarters, which the AR(4) fits of the prior need
dt = d.Date(n0+1:end);          % the quarters of the estimation sample
fprintf('data %s to %s, %d quarters; the first %d are initial values\n', ...
    string(d.Date(1), 'yyyyQQQ'), string(d.Date(end), 'yyyyQQQ'), height(d), n0);

%% ---- the VAR and the responses to the premium shock ----
rng(seed, 'twister');
res = bvar.models.var_ncp(Y(1:n0, :), Y(n0+1:end, :), p, 'lev', lev, 'nsim', nsim);
irf = zeros(n, n, H, nsim);
for r = 1:nsim
    A = reshape(res.A(r, :), k, n);
    L = chol(squeeze(res.Sig(r, :, :)), 'lower');
    irf(:, :, :, r) = bvar.structural.irf_redu(A(2:end, :), L, H, n);
end
lvl = irf;
lvl(cum, :, :, :) = cumsum(irf(cum, :, :, :), 3)/4;      % 100 times the log change
share = bvar.structural.fevd(lvl);
q = quantile(squeeze(lvl(:, j, :, :)), [.05 .5 .95], 3);         % n x H x 3
sq = quantile(squeeze(share(:, j, vh, :)), [.05 .5 .95], 3);     % n x 3 x 3
chk = zeros(1, 5);
chk(4) = max(abs(sum(share, 2) - 1), [], 'all');
fprintf('\n%d quarters in the likelihood, c1 = %.4f, log marginal likelihood %.2f\n', ...
    numel(dt), res.c1, res.lml);
fprintf('responses to a one-standard-deviation premium shock, median [5th, 95th percentile]\n');
for i = 1:n
    fprintf('  %-14s', vname(i));
    fprintf(' h%-2d %6.2f [%6.2f %6.2f]', [hs; q(i, hs+1, 2); q(i, hs+1, 1); q(i, hs+1, 3)]);
    fprintf('\n');
end
fprintf('  the lowest median response\n');
for i = [1:4 6:8]
    [m, h] = min(q(i, :, 2));
    fprintf('    %-14s %6.2f [%6.2f %6.2f] after %d quarters\n', vname(i), m, q(i, h, 1), ...
        q(i, h, 3), h - 1);
end
fprintf(['share of the forecast error variance due to the premium shock, percent, %d, %d and ' ...
    '%d quarters ahead\n'], vh);
for i = 1:n
    fprintf('  %-14s', vname(i));
    fprintf(' %5.1f [%5.1f %5.1f]', 100*[sq(i, :, 2); sq(i, :, 1); sq(i, :, 3)]);
    fprintf('\n');
end

%% ---- historical decomposition of GDP and investment ----
iv = [3 2];                     % GDP and investment
Yfull = Y(n0-p+1:end, :);       % the last p initial values, then the estimation sample
T = numel(dt);
C = zeros(T, 2, nhd); B = zeros(T, 2, nhd);
for r = 1:nhd
    A = reshape(res.A(r, :), k, n);
    L = chol(squeeze(res.Sig(r, :, :)), 'lower');
    [contrib, base] = bvar.structural.hist_decomp(Yfull, A, L);
    C(:, :, r) = squeeze(contrib(:, iv, j));
    B(:, :, r) = base(:, iv);
    chk(3) = max(chk(3), max(abs(Yfull(p+1:end, :) - base - sum(contrib, 3)), [], 'all'));
end
Yt = Y(n0+1:end, iv);
fprintf(['\nfrom the NBER peak to the trough, 100 times the log change: the change, the change ' ...
    'less that of the base path,\nand the part due to premium shocks and its share of the ' ...
    'second, median [5th, 95th percentile]\n']);
for e = 1:size(rec, 1)
    in = dt > qdate(rec(e, 1:2)) & dt <= qdate(rec(e, 3:4));
    act = sum(Yt(in, :), 1)/4;
    gap = act' - squeeze(sum(B(in, :, :), 1))/4;             % 2 x nhd
    con = squeeze(sum(C(in, :, :), 1))/4;
    qc = quantile(con, [.05 .5 .95], 2);
    qs = quantile(con./gap, [.05 .5 .95], 2);
    fprintf('  %s to %s\n', string(qdate(rec(e, 1:2)), 'yyyyQQQ'), ...
        string(qdate(rec(e, 3:4)), 'yyyyQQQ'));
    for i = 1:2
        fprintf(['    %-11s %6.1f, less the base path %6.1f, premium shocks %6.1f ' ...
            '[%6.1f %6.1f], share %4.0f%% [%4.0f %4.0f]\n'], vname(iv(i)), act(i), ...
            median(gap(i, :)), ...
            qc(i, [2 1 3]), 100*qs(i, [2 1 3]));
    end
end
% four-quarter growth, 100 times the log change
C4 = movsum(C, [3 0], 1, 'Endpoints', 'discard')/4;
G4 = movsum(Yt - B, [3 0], 1, 'Endpoints', 'discard')/4;
qC4 = quantile(C4, [.05 .5 .95], 3);
g4 = median(G4, 3);

%% ---- checks ----
A = reshape(res.A(1, :), k, n); Sig1 = squeeze(res.Sig(1, :, :));
L = chol(Sig1, 'lower');
chk(1) = max(abs(L*L' - Sig1), [], 'all');
irf1 = bvar.structural.irf_redu(A(2:end, :), L, H, n);
fw = zeros(n, n, H);                          % the VAR run forward from each shock
for s = 1:n
    x = zeros(n, p + H);
    x(:, p + 1) = L(:, s);
    for h = 2:H
        for l = 1:p
            x(:, p + h) = x(:, p + h) + A(2 + (l-1)*n:1 + l*n, :)'*x(:, p + h - l);
        end
    end
    fw(:, s, :) = x(:, p + 1:end);
end
chk(2) = max(abs(fw - irf1), [], 'all');
ord = [4 3 2 1 5 8 7 6];                      % each block reversed, the premium still fifth
Lo = chol(Sig1(ord, ord), 'lower');
Lo(ord, :) = Lo;                              % its rows back in the order of the data
irf2 = bvar.structural.irf_redu(A(2:end, :), Lo, H, n);
chk(5) = max(abs(irf2(:, j, :) - irf1(:, j, :)), [], 'all');
fprintf(['\nchecks: L*L'' - Sig %.1e; responses - the VAR run forward %.1e; data - base - ' ...
    'contributions %.1e;\nvariance shares - 1 %.1e; premium responses with each block ' ...
    'reversed - in the original order %.1e\n'], chk);
assert(all(chk < 1e-8), 'a check failed');

%% ---- figures ----
fig = figure('Position', [100 100 1100 560]);
tiledlayout(2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
hz = 0:H-1;
for i = 1:n
    nexttile; hold on
    hb = bvar.util.shaded_band(hz, q(i, :, 1), q(i, :, 3));
    hm = plot(hz, q(i, :, 2), 'k', 'LineWidth', 1.4);
    yline(0, 'k:');
    hold off; box off; xlim([0 H-1]); title(vname(i));
    if i > 4, xlabel('quarters'); end
end
lg = legend([hb hm], {'90 percent credible band', 'posterior median'}, 'Orientation', ...
    'horizontal');
lg.Layout.Tile = 'south';
exportgraphics(fig, fullfile(tdir, 'fig_responses.png'), 'Resolution', 150);

fig = figure('Position', [100 100 920 620]);
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
x = dt(4:end);
for i = 1:2
    nexttile; hold on
    hb = bvar.util.shaded_band(x, qC4(:, i, 1), qC4(:, i, 3));
    ht = plot(x, g4(:, i), 'Color', [.55 .55 .55], 'LineWidth', .9);
    hm = plot(x, qC4(:, i, 2), 'k', 'LineWidth', 1.3);
    yline(0, 'k:');
    yl = ylim;
    for e = 1:size(rec, 1)
        hr = fill([qdate(rec(e, 1:2)) qdate(rec(e, 3:4)) qdate(rec(e, 3:4)) ...
            qdate(rec(e, 1:2))], yl([1 1 2 2]), [.85 .9 .97], 'EdgeColor', 'none');
        uistack(hr, 'bottom');
    end
    xlim(x([1 end])); ylim(yl); hold off; box off; ylabel('100 times the log change');
    title("four-quarter growth of " + vname(iv(i)) + ": the part due to premium shocks");
end
lg = legend([hb hm ht hr], {'90 percent credible band', 'posterior median', ...
    'growth less that of the base path', 'NBER recession'}, 'Orientation', 'horizontal');
lg.Layout.Tile = 'south';
exportgraphics(fig, fullfile(tdir, 'fig_decomposition.png'), 'Resolution', 150);

fprintf('\nbuild finished in %.1f minutes\n', toc(t_all)/60);
diary off
