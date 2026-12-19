% bvar.forecast.simulate - h-step predictive distribution of a reduced-form VAR
% whose error covariance or coefficients vary over time, from ONE posterior
% draw, with the log predictive likelihood of the realized value at each
% horizon.
%
%   [yhat, lden, ljoint, sdev] = bvar.forecast.simulate(spec, draw, cfg)
%
%   spec : which covariance the errors have
%            'gauss' : constant, draw.Sig
%            'csv'   : exp(h_t)*Sig with h_t a zero-mean AR(1), the model of
%                      bvar.models.var_csv
%            'oisv'  : B0\diag(exp(h_t))/B0' with one zero-mean AR(1) per
%                      equation, the order-invariant model of bvar.models.var_sv
%            'tvpsv' : L_t\diag(exp(h_t))/L_t', the model of
%                      bvar.models.tvpvar_sv, whose coefficients, the free
%                      elements l_t of L_t and the log-volatilities h_t are
%                      random walks
%   draw : one posterior draw. Every spec reads
%            A    : k x n coefficients, intercept first, k = n*p + 1
%          and the fields of its spec
%            'gauss' : Sig (n x n)
%            'csv'   : Sig (n x n), h_T, phi, sigh2 (scalars)
%            'oisv'  : impact (n x n, B0), h_T, phi, sig2 (1 x n each)
%            'tvpsv' : l_T (m x 1, m = n*(n-1)/2, the free elements of L_T
%                      row by row), h_T (n x 1), Q (n*k x n*k), S (m x m),
%                      sigh2 (n x 1), with A, l_T and h_T at the forecast
%                      origin T, as res.draws of bvar.models.tvpvar_sv holds
%                      them under its default 'tkeep'
%   cfg  : ylag (n x p, most recent column first), H, and yobs (H x n, the
%          realized values) when the scores are wanted; rows of yobs that are
%          missing or not finite are skipped
%   yhat   : H x n conditional mean, which does not depend on the volatility;
%            with 'tvpsv' it depends on the simulated coefficients
%   lden   : H x n log predictive likelihood of each variable given the
%            simulated path, NaN where yobs has no row
%   ljoint : H x 1 the same jointly over all n variables
%   sdev   : H x n predictive standard deviation given that path
%
% THE DATA PATH IS NOT SIMULATED. The volatility is simulated, and with 'tvpsv'
% the coefficients and L_t as well. The data path is integrated out
% analytically, so lden and ljoint are exact given the simulated path.
% Averaging exp(lden) over draws integrates over the parameters and the
% simulated path together. With 'gauss' the result equals that of
% bvar.forecast.predictive for the same draw. A call consumes no random
% numbers with 'gauss', H standard normals with 'csv', H*n with 'oisv' and
% H*(n*k + m + n) with 'tvpsv'. At each horizon 'tvpsv' draws those of the
% coefficients, then those of l_t, then those of h_t.
%
% See:
% Chan, J.C.C. (2023). Comparing Stochastic Volatility Specifications for Large
% Bayesian VARs, Journal of Econometrics, 235(2): 1419-1446.

function [yhat, lden, ljoint, sdev] = simulate(spec, draw, cfg)
spec = lower(char(string(spec)));
tvp = strcmp(spec, 'tvpsv');
A = draw.A;
[k, n] = size(A);
p = (k - 1)/n;
assert(p == fix(p) && p >= 1, 'bvar:forecast:simulate:badDims', ...
    'draw.A must be (n*p+1) by n');
assert(isequal(size(cfg.ylag), [n p]), 'bvar:forecast:simulate:badLags', ...
    'cfg.ylag must be %d by %d', n, p);
H = cfg.H;
yobs = [];
if isfield(cfg, 'yobs'), yobs = cfg.yobs; end

    % ---- the simulated part: the covariance at each horizon ----
Sg = cell(H, 1);
switch spec
    case 'gauss'
        for j = 1:H, Sg{j} = draw.Sig; end
    case 'csv'
        h = draw.h_T;  phi = draw.phi;  sdh = sqrt(draw.sigh2);
        for j = 1:H
            h = phi*h + sdh*randn;
            Sg{j} = exp(h)*draw.Sig;
        end
    case 'oisv'
        B0 = draw.impact;
        h = draw.h_T(:);  phi = draw.phi(:);  sdh = sqrt(draw.sig2(:));
        for j = 1:H
            h = phi.*h + sdh.*randn(n,1);
            Sg{j} = B0\diag(exp(h))/B0';
        end
    case 'tvpsv'        % the coefficients as well
        [Ym, Vm] = tvp_moments(draw, cfg.ylag, H, n, k, p);
    otherwise
        error('bvar:forecast:simulate:badSpec', ...
            'spec must be ''gauss'', ''csv'', ''oisv'' or ''tvpsv''; got ''%s''', spec);
end

    % ---- the moving-average matrices, Psi(:,:,i+1) is Psi_i ----
cst = A(1,:)';
Phi = reshape(A(2:end,:)', n, n, p);
Psi = zeros(n, n, H);  Psi(:,:,1) = eye(n);
for j = 2:H
    for l = 1:min(j-1, p)
        Psi(:,:,j) = Psi(:,:,j) + Phi(:,:,l)*Psi(:,:,j-l);
    end
end

yhat = zeros(H, n);
lden = nan(H, n);
ljoint = nan(H, 1);
sdev = zeros(H, n);
yl = cfg.ylag;

for j = 1:H
    if tvp
        yh = Ym(:,j);
        V = Vm(:,:,j);
    else
            % the mean iterates the VAR and does not involve the volatility
        yh = cst;
        for l = 1:p, yh = yh + Phi(:,:,l)*yl(:,l); end
        yl = [yh, yl(:,1:p-1)];

            % the variance given the simulated path
        V = zeros(n);
        for i = 0:j-1
            V = V + Psi(:,:,i+1)*Sg{j-i}*Psi(:,:,i+1)';
        end
    end
    yhat(j,:) = yh';
    V = (V + V')/2;
    dV = diag(V)';
    sdev(j,:) = sqrt(dV);

    if ~isempty(yobs) && size(yobs,1) >= j && all(isfinite(yobs(j,:)))
        u = yobs(j,:) - yh';
        lden(j,:) = -.5*log(2*pi*dV) - .5*u.^2./dV;
        CV = chol(V, 'lower');
        z = CV\u';
        ljoint(j) = -n/2*log(2*pi) - sum(log(diag(CV))) - .5*(z'*z);
    end
end
end

function [Ym, Vm] = tvp_moments(draw, yl, H, n, k, p)
% the means and covariances of y_{T+1}, ..., y_{T+H} given simulated random-walk
% paths of the coefficients, of l_t and of h_t; G(:,:,j,s) is the response of
% y_{T+j} to the error at T+s
nk = n*k;  m = n*(n-1)/2;
assert(all(isfield(draw, {'l_T', 'h_T', 'Q', 'S', 'sigh2'})) ...
    && numel(draw.l_T) == m && numel(draw.h_T) == n && numel(draw.sigh2) == n ...
    && isequal(size(draw.Q), [nk nk]) && isequal(size(draw.S), [m m]), ...
    'bvar:forecast:simulate:badDraw', ['tvpsv: draw needs l_T (%d), h_T (%d), ' ...
    'Q (%d x %d), S (%d x %d) and sigh2 (%d)'], m, n, nk, nk, m, m, n);
CQ = chol(draw.Q, 'lower');  CS = chol(draw.S, 'lower');
b = draw.A(:);  l = draw.l_T(:);  h = draw.h_T(:);  sdh = sqrt(draw.sigh2(:));
L_id = nonzeros(tril(reshape(1:n^2, n, n), -1)');
Phi = zeros(n, n, p, H);  Sg = zeros(n, n, H);  G = zeros(n, n, H, H);
Ym = zeros(n, H);  Vm = zeros(n, n, H);
for j = 1:H
    b = b + CQ*randn(nk, 1);
    l = l + CS*randn(m, 1);
    h = h + sdh.*randn(n, 1);
    At = reshape(b, k, n);
    Phi(:,:,:,j) = reshape(At(2:end,:)', n, n, p);
    L = eye(n);  L(L_id) = l;
    Sg(:,:,j) = L\diag(exp(h))/L';
    yh = At(1,:)';
    for i = 1:p, yh = yh + Phi(:,:,i,j)*yl(:,i); end
    yl = [yh, yl(:,1:p-1)];
    Ym(:,j) = yh;
    G(:,:,j,j) = eye(n);
    for s = 1:j-1
        for i = 1:min(p, j-s)
            G(:,:,j,s) = G(:,:,j,s) + Phi(:,:,i,j)*G(:,:,j-i,s);
        end
    end
    for s = 1:j
        Vm(:,:,j) = Vm(:,:,j) + G(:,:,j,s)*Sg(:,:,s)*G(:,:,j,s)';
    end
end
end
