%% make_data - build financial_Q.csv: the six quarterly US series of the VAR of Furlanetto,
% Ravazzolo and Sarferaz (2019), from 1983Q4 to 2019Q4
%
% GDP, the deflator, investment and the 3-month Treasury bill rate come from FRED. The S&P 500
% and the spread between Baa corporate bond yields and the federal funds rate come from the
% FRED-MD file of the code repository bayesian-macroeconometrics, which holds the monthly log
% changes of the index and the spread in levels. GDP, the deflator, investment and the S&P 500
% are 100 times logs. The S&P 500 is deflated by the GDP deflator and set to zero in the first
% quarter. The bill rate and the spread are averages over the three months of the quarter, in
% percent. Each quarter is dated by its first day. The downloads go to tempdir.
%
% Usage, from anywhere:  run tutorials/sign_accept_reject/make_data.m

tdir = fileparts(mfilename('fullpath'));
ddir = fullfile(tempdir, 'bvar_sign_accept_reject_downloads');
if ~exist(ddir, 'dir'), mkdir(ddir); end
opt = weboptions('UserAgent', 'curl', 'Timeout', 60);    % FRED answers command-line agents only
fred = "https://fred.stlouisfed.org/graph/fredgraph.csv?id=";
dq = (datetime(1983, 10, 1):calmonths(3):datetime(2019, 10, 1))';
dq.Format = 'yyyy-MM-dd';
nq = numel(dq);

%% ---- quarterly series: 100 times the log ----
qid = ["GDPC1" "GDPDEF" "GPDIC1"];
G = zeros(nq, numel(qid));
for i = 1:numel(qid)
    t = readtable(websave(fullfile(ddir, qid(i) + ".csv"), fred + qid(i), opt));
    [ok, loc] = ismember(dq, t.observation_date);
    assert(all(ok), '%s lacks a quarter of the sample', qid(i));
    G(:, i) = 100*log(t{loc, 2});
end

%% ---- the bill rate: average over the quarter ----
t = readtable(websave(fullfile(ddir, 'TB3MS.csv'), fred + "TB3MS", opt));
tb = qavg(t.observation_date, t.TB3MS, dq);

%% ---- the S&P 500 and the spread from FRED-MD ----
t = readtable(websave(fullfile(ddir, 'FRED-MD.csv'), ['https://raw.githubusercontent.com/' ...
    'joshuaccchan/bayesian-macroeconometrics/main/code/matlab/chapter11/FRED-MD.csv'], opt), ...
    'VariableNamingRule', 'preserve');
ym = round(12*t.Date);                  % the file dates month m of year y as y + m/12
dm = datetime(floor((ym - 1)/12), mod(ym - 1, 12) + 1, 1);
dl = t.("S&P 500");
assert(all(isfinite(dl)), 'the S&P 500 has a missing month');
idx = exp(cumsum(dl));                  % the index relative to the month before the file starts
sp = 100*log(qavg(dm, idx, dq)) - G(:, 2);      % less the log of the GDP deflator
sp = sp - sp(1);
spread = qavg(dm, t.BAAFFM, dq);

%% ---- write ----
d = table(dq, G(:, 1), G(:, 2), tb, G(:, 3), sp, spread, 'VariableNames', ...
    ["Date" "GDPC1" "GDPDEF" "TB3MS" "GPDIC1" "SP500" "BAAFFM"]);
writetable(d, fullfile(tdir, 'financial_Q.csv'));
fprintf('wrote financial_Q.csv: %d quarters, %s to %s\n', nq, string(dq(1), 'yyyy-MM'), ...
    string(dq(end), 'yyyy-MM'));
fprintf('%-10s %9s %9s %9s %9s\n', 'column', 'first', 'last', 'min', 'max');
for j = 2:width(d)
    x = d{:, j};
    fprintf('%-10s %9.2f %9.2f %9.2f %9.2f\n', d.Properties.VariableNames{j}, x(1), x(end), ...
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
