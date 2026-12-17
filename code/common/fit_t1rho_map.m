function [T1rho_map, R2_map] = fit_t1rho_map(img, tsl_ms, model_type, mask)
% FIT_T1RHO_MAP Pixel-wise 2-parameter or 3-parameter T1rho map reconstruction.
% Frames 1..4 correspond to tsl_ms; frame 5 is the SAT image (tau_SL -> Inf).

[H, W, ~] = size(img);

if nargin < 4 || isempty(mask)
    mask = max(img(:,:,1:4), [], 3) > 0.03 * max(img(:));
end

T1rho_map = nan(H, W);
R2_map    = nan(H, W);
tsl       = double(tsl_ms(:));

opts = optimset('Display', 'off', 'MaxIter', 300, 'MaxFunEvals', 600, ...
                'TolX', 1e-4, 'TolFun', 1e-4);

for idx = find(mask)'
    [r, c] = ind2sub([H, W], idx);

    if strcmpi(model_type, '2p')
        y = squeeze(double(img(r, c, 1:4)));

        % Log-linear initial guess
        p0 = polyfit(tsl, log(max(y, 1e-3)), 1);
        T0 = min(max(-1 / min(p0(1), -1e-4), 5), 500);
        A0 = min(max(exp(p0(2)), 1), 1e5);

        err = @(x) sum((y - x(1) * exp(-tsl / x(2))).^2) + 1e12 * (x(2) < 1 || x(2) > 1000);
        x   = fminsearch(err, [A0, T0], opts);

        y_hat = x(1) * exp(-tsl / x(2));
    else
        % Frame 5 (SAT) anchors the bSSFP steady-state baseline offset B
        y  = squeeze(double(img(r, c, 1:5)));
        B0 = y(5);

        p0 = polyfit(tsl, log(max(y(1:4) - B0, 1e-2)), 1);
        T0 = min(max(-1 / min(p0(1), -1e-4), 5), 500);
        A0 = max(y(4) - B0, 1);

        err = @(x) sum((y - [x(1) * exp(-tsl / x(2)) + x(3); x(3)]).^2) + 1e12 * (x(2) < 1 || x(2) > 1000);
        x   = fminsearch(err, [A0, T0, B0], opts);

        y_hat = [x(1) * exp(-tsl / x(2)) + x(3); x(3)];
    end

    T1rho_map(r, c) = x(2);
    R2_map(r, c)    = 1 - sum((y - y_hat).^2) / max(sum((y - mean(y)).^2), 1e-12);
end
end
