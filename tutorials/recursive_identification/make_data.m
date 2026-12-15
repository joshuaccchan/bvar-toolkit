%% make_data - build ebp_Q.csv: the eight quarterly US series of the VAR of Gilchrist and
% Zakrajsek (2012), from 1973Q1 to 2019Q4
%
% The national accounts series and the interest rates come from FRED, the excess bond premium from
% the Federal Reserve Board and the S&P 500 from the FRED-MD file of the code repository
% bayesian-macroeconometrics, which holds its monthly log changes. Growth rates and the stock
% return are annualized, in percent. The premium and the interest rates are averages over the
% three months of the quarter. Each quarter is dated by its first day. The downloads go to tempdir.
%
% Usage, from anywhere:  run tutorials/recursive_identification/make_data.m

tdir = fileparts(mfilename('fullpath'));
ddir = fullfile(tempdir, 'bvar_recursive_identification_downloads');
if ~exist(ddir, 'dir'), mkdir(ddir); end
opt = weboptions('UserAgent', 'curl', 'Timeout', 60);    % FRED answers command-line agents only
fred = "https://fred.stlouisfed.org/graph/fredgraph.csv?id=";
dq = (datetime(1973, 1, 1):calmonths(3):datetime(2019, 10, 1))';
dq.Format = 'yyyy-MM-dd';
nq = numel(dq);

%% ---- quarterly series: 400 times the log difference ----
qid = ["PCECC96" "A008RA3Q086SBEA" "GDPC1" "GDPDEF"];
G = zeros(nq, numel(qid));
for i = 1:numel(qid)
    t = readtable(websave(fullfile(ddir, qid(i) + ".csv"), fred + qid(i), opt));
    [ok, loc] = ismember([dq(1) - calmonths(3); dq], t.observation_date);
    assert(all(ok), '%s lacks a quarter of the sample', qid(i));
    G(:, i) = 400*diff(log(t{loc, 2}));
end

%% ---- monthly series: averages over the quarter ----
mid = ["GS10" "FEDFUNDS" "TB3MS"];
R = zeros(nq, numel(mid));
for i = 1:numel(mid)
    t = readtable(websave(fullfile(ddir, mid(i) + ".csv"), fred + mid(i), opt));
    R(:, i) = qavg(t.observation_date, t{:, 2}, dq);
end
t = readtable(websave(fullfile(ddir, 'ebp_csv.csv'), ...
    'https://www.federalreserve.gov/econres/notes/feds-notes/ebp_csv.csv', opt));
ebp = qavg(t.date, t.ebp, dq);

%% ---- the excess return of the S&P 500 ----
t = readtable(websave(fullfile(ddir, 'FRED-MD.csv'), ['https://raw.githubusercontent.com/' ...
    'joshuaccchan/bayesian-macroeconometrics/main/code/matlab/chapter11/FRED-MD.csv'], opt), ...
    'VariableNamingRule', 'preserve');
ym = round(12*t.Date);                  % the file dates month m of year y as y + m/12
dm = datetime(floor((ym - 1)/12), mod(ym - 1, 12) + 1, 1);
xr = 400*3*qavg(dm, t.("S&P 500"), dq) - R(:, 3);   % the log change over the quarter less the bill

%% ---- write ----
d = table(dq, G(:, 1), G(:, 2), G(:, 3), G(:, 4), ebp, xr, R(:, 1), R(:, 2), 'VariableNames', ...
    ["Date" qid "EBP" "SP500" "GS10" "FEDFUNDS"]);
writetable(d, fullfile(tdir, 'ebp_Q.csv'));
fprintf('wrote ebp_Q.csv: %d quarters, %s to %s\n', nq, string(dq(1), 'yyyy-MM'), ...
    string(dq(end), 'yyyy-MM'));
fprintf('%-16s %8s %8s %8s %8s\n', 'column', 'mean', 'sd', 'min', 'max');
for j = 2:width(d)
    x = d{:, j};
    fprintf('%-16s %8.2f %8.2f %8.2f %8.2f\n', d.Properties.VariableNames{j}, mean(x), std(x), ...
        min(x), max(x));
end

function y = qavg(dates, x, dq)
% the average of the monthly series x over the three months of each quarter that starts at dq
y = zeros(numel(dq), 1);
for q = 1:numel(dq)
    [ok, loc] = ismember(dq(q) + calmonths(0:2)', dates);
    assert(all(ok) && all(isfinite(x(loc))), 'a month of %s is missing', ...
        string(dq(q), 'yyyy-MM'));
    y(q) = mean(x(loc));
end
end
