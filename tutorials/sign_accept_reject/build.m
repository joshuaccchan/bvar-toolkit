%% build - regenerate the figures and numbers of tutorials/sign_accept_reject/README.md
%
% The VAR of Furlanetto, Ravazzolo and Sarferaz (2019): six quarterly US series in levels with
% five lags, and five shocks identified by the signs of their impact responses. The data are
% financial_Q.csv, 1983Q4 to 2019Q4, whose first five quarters are initial values. The VAR is
% estimated under the natural conjugate prior, with the shrinkage chosen by the marginal
% likelihood. The restrictions are imposed by a variant of the accept-reject algorithm of
% Rubio-Ramirez, Waggoner and Zha (2010): each candidate pairs a new posterior draw with a new
% rotation, and it is kept only when column i of its impact matrix satisfies the restrictions of
% shock i. The figure goes next to this file and the log to tempdir.
%
% Usage, from anywhere:  run tutorials/sign_accept_reject/build.m

tdir = fileparts(mfilename('fullpath'));
repo = fileparts(fileparts(tdir));
logf = fullfile(tempdir, 'bvar_sign_accept_reject_build_log.txt');
if exist(logf, 'file'), delete(logf); end
diary(logf);
fprintf('tutorials/sign_accept_reject/build.m, %s, MATLAB %s\n', ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), version);
t_all = tic;
run(fullfile(repo, 'setup.m'));

%% ---- settings ----
p = 5; H = 21; nacc = 1000; batch = 20000; seed = 1;
nboot = 1000;                   % resamples of the accepted draws, for the bands that exclude zero
lev = 1:6;                      % every variable in levels: prior mean one on the own first lag
vname = ["GDP" "deflator" "bill rate" "investment" "real S&P 500" "spread"];
shock = ["supply" "demand" "monetary" "investment" "financial" "residual"];
j = 5;                          % the financial shock
    % impact signs, one column per shock: +1 or -1, NaN for free (Table 1 of the paper)
S = [ 1 -1 NaN NaN  1 NaN;      % supply
      1  1   1 NaN NaN NaN;     % demand
      1  1  -1 NaN NaN NaN;     % monetary
      1  1   1 NaN  -1 NaN;     % investment
      1  1   1 NaN   1 NaN]';   % financial
    % ranking restrictions, each row times the column Ridx of the impact matrix below zero:
    % investment less GDP for the demand shock, GDP less investment for the other two
Rineq = [-1 0 0 1 0 0; 1 0 0 -1 0 0; 1 0 0 -1 0 0];
Ridx = [2; 4; 5];
hs = [0 1 2 4 8 12 20];         % horizons printed
vh = [1 5 20];                  % horizons of the variance shares, as in the paper
vc = 8;                         % horizon compared with tutorials/recursive_identification

%% ---- data ----
d = readtable(fullfile(tdir, 'financial_Q.csv'));
Y = d{:, 2:7};
n = 6; k = 1 + n*p; n0 = 5;     % five initial quarters, the lags of the first likelihood quarter
fprintf('data %s to %s, %d quarters; the first %d are initial values\n', ...
    string(d.Date(1), 'yyyyQQQ'), string(d.Date(end), 'yyyyQQQ'), height(d), n0);

%% ---- the shrinkage, then the accept-reject algorithm ----
r0 = bvar.models.var_ncp(Y(1:n0, :), Y(n0+1:end, :), p, 'lev', lev, 'nsim', 0);
fprintf('\n%d quarters in the likelihood, c1 = %.4f, log marginal likelihood %.2f\n', ...
    size(Y, 1) - n0, r0.c1, r0.lml);
rng(seed, 'twister');
Aacc = zeros(nacc, k*n); Lacc = zeros(n, n, nacc); Sacc = zeros(n, n, nacc);
na = 0; ncand = 0; t0 = tic;
while na < nacc
    res = bvar.models.var_ncp(Y(1:n0, :), Y(n0+1:end, :), p, 'lev', lev, 'c1', r0.c1, ...
        'nsim', batch);
    for r = 1:batch
        ncand = ncand + 1;
        Sig = reshape(res.Sig(r, :, :), n, n);
        [Q, ~] = bvar.structural.qr_sign(randn(n));
        [ok, L] = bvar.structural.sign_restrict(chol(Sig, 'lower')*Q, S, Rineq, Ridx);
        if ok
            na = na + 1;
            Aacc(na, :) = res.A(r, :); Lacc(:, :, na) = L; Sacc(:, :, na) = Sig;
            if na == nacc, break; end
        end
    end
end
fprintf('accepted %d of %d candidates, a rate of %.2e, in %.1f minutes\n', na, ncand, ...
    na/ncand, toc(t0)/60);

%% ---- responses and variance shares ----
irf = zeros(n, n, H, nacc);
for r = 1:nacc
    A = reshape(Aacc(r, :), k, n);
    irf(:, :, :, r) = bvar.structural.irf_redu(A(2:end, :), Lacc(:, :, r), H, n);
end
share = bvar.structural.fevd(irf);
ext = cat(1, irf, irf(4, :, :, :) - irf(1, :, :, :));      % add the ratio of investment to GDP
ename = [vname "invest/GDP"];
q = quantile(squeeze(ext(:, j, :, :)), [.05 .5 .95], 3);    % n+1 x H x 3
fprintf('\nresponses to a one-standard-deviation financial shock, median [5th, 95th percentile]\n');
for i = 1:n+1
    fprintf('  %-13s', ename(i));
    fprintf(' h%-2d %6.2f [%6.2f %6.2f]', [hs; q(i, hs+1, 2); q(i, hs+1, 1); q(i, hs+1, 3)]);
    fprintf('\n');
end
    % the edges of the bands are estimated from nacc draws, so each statement that a band
    % excludes zero is checked on nboot resamples of the draws
ib = randi(nacc, nacc, nboot);
fprintf(['  the largest median response and its quarter; the quarters whose band excludes ' ...
    'zero, and those\n  where it does so in at least 95 percent of %d resamples of the ' ...
    'draws\n'], nboot);
for i = [1 4 5 6 7]
    if i == 6, [m, h] = min(q(i, :, 2)); else, [m, h] = max(q(i, :, 2)); end
    ex = find(q(i, :, 1) > 0 | q(i, :, 3) < 0) - 1;
    x = squeeze(ext(i, j, :, :));                           % H x nacc
    cnt = zeros(H, 1);
    for b = 1:nboot
        qb = quantile(x(:, ib(:, b)), [.05 .95], 2);
        cnt = cnt + (qb(:, 1) > 0 | qb(:, 2) < 0);
    end
    fprintf(['    %-13s %6.2f after %2d quarters; band excludes zero at quarters %s, ' ...
        'stable %s\n'], ename(i), m, h - 1, mat2str(ex), mat2str(find(cnt >= .95*nboot)' - 1));
end
sq = quantile(squeeze(share(:, j, vh, :)), [.05 .5 .95], 3);  % n x 3 x 3
fprintf(['share of the forecast error variance due to the financial shock, percent, %d, %d ' ...
    'and %d quarters ahead, median [5th, 95th percentile]\n'], vh);
for i = 1:n
    fprintf('  %-13s', vname(i));
    fprintf(' %5.1f [%5.1f %5.1f]', 100*[sq(i, :, 2); sq(i, :, 1); sq(i, :, 3)]);
    fprintf('\n');
end
sc = 100*quantile(squeeze(share([1 4], j, vc, :)), [.05 .5 .95], 2);
fprintf(['the same shares %d quarters ahead: GDP %.1f [%.1f %.1f], investment %.1f [%.1f ' ...
    '%.1f]\n'], vc, sc(1, [2 1 3]), sc(2, [2 1 3]));
fprintf('median share of each shock in the variance of GDP and investment, percent\n');
for i = [1 4]
    for h = 1:numel(vh)
        vals = 100*median(squeeze(share(i, :, vh(h), :)), 2)';
        fprintf('  %-13s %2d', vname(i), vh(h));
        fprintf(' %s %s', [shock; compose("%.1f", vals)]);
        fprintf('; sum %.1f\n', sum(vals));
    end
end

%% ---- checks ----
chk = zeros(1, 4);
viol = 0;
for r = 1:nacc
    L = Lacc(:, :, r);
    chk(1) = max(chk(1), max(abs(L*L' - Sacc(:, :, r)), [], 'all'));
    s = S; f = ~isnan(s);
    viol = viol + any(sign(L(:, 1:5)) ~= s & f, 'all') ...
        + any(sum(Rineq.*L(:, Ridx)', 2) >= 0);
end
chk(4) = viol;
A = reshape(Aacc(1, :), k, n); L = Lacc(:, :, 1);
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
chk(2) = max(abs(fw - irf(:, :, :, 1)), [], 'all');
chk(3) = max(abs(sum(share, 2) - 1), [], 'all');
fprintf(['\nchecks: L*L'' - Sig %.1e; responses - the VAR run forward %.1e; variance shares ' ...
    '- 1 %.1e;\naccepted draws that break a restriction: %d\n'], chk);
assert(all(chk(1:3) < 1e-8) && chk(4) == 0, 'a check failed');

%% ---- figure ----
fig = figure('Position', [100 100 1000 560]);
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
hz = 0:H-1;
for i = 1:n
    nexttile; hold on
    hb = bvar.util.shaded_band(hz, q(i, :, 1), q(i, :, 3));
    hm = plot(hz, q(i, :, 2), 'k', 'LineWidth', 1.4);
    yline(0, 'k:');
    hold off; box off; xlim([0 H-1]); title(vname(i));
    if i > 3, xlabel('quarters'); end
end
lg = legend([hb hm], {'90 percent credible band', 'posterior median'}, 'Orientation', ...
    'horizontal');
lg.Layout.Tile = 'south';
exportgraphics(fig, fullfile(tdir, 'fig_responses.png'), 'Resolution', 150);

fprintf('\nbuild finished in %.1f minutes\n', toc(t_all)/60);
diary off
