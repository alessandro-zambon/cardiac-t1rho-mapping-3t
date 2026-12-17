function [T1rho_2p, T1rho_3p, R2_2p, R2_3p] = reconstructT1rhoMap(img, tSL, model_mode)
% RECONSTRUCTT1RHOMAP Pixel-wise 2-parameter and 3-parameter T1rho fitting.
% Used in Parts 1 and 2 (uses lsqcurvefit when Optimization Toolbox is installed,
% otherwise falls back to base MATLAB fminsearch).
% Optional model_mode: 'both' (default) or '3p'.

    if nargin < 3 || isempty(model_mode)
        model_mode = 'both';
    end
    do_2p = strcmpi(model_mode, 'both') || strcmpi(model_mode, '2p');
    do_3p = strcmpi(model_mode, 'both') || strcmpi(model_mode, '3p');

    [Nx, Ny, Nframes] = size(img);
    if Nframes ~= 5
        error('Expected 5 dynamic frames (4 spin-lock times + 1 SAT).');
    end

    T1rho_2p = nan(Nx, Ny);
    T1rho_3p = nan(Nx, Ny);
    R2_2p    = nan(Nx, Ny);
    R2_3p    = nan(Nx, Ny);

    % Background mask from the tau_SL = 0 ms frame (frame 4)
    ref_img = img(:, :, 4);
    mask = ref_img > 0.08 * max(ref_img(:));

    % Model SAT as a very large tSL (1e5 ms) so the exponential term vanishes
    tSL_2p = tSL(:);
    tSL_3p = [tSL(:); 1e5];

    use_lsq = exist('lsqcurvefit', 'file') == 2;
    if use_lsq
        opts = optimoptions('lsqcurvefit', 'Display', 'off', ...
                            'MaxIterations', 300, 'FunctionTolerance', 1e-6);
    else
        opts = optimset('Display', 'off', 'MaxIter', 300, ...
                        'MaxFunEvals', 600, 'TolX', 1e-4, 'TolFun', 1e-4);
    end

    % Model parameters: p(1) = A, p(2) = T1rho [ms], p(3) = B
    model_2p = @(p, t) p(1) .* exp(-t ./ p(2));
    model_3p = @(p, t) p(1) .* exp(-t ./ p(2)) + p(3);

    lb_2p = [0, 1];        ub_2p = [Inf, 1000];
    lb_3p = [0, 1, -Inf];  ub_3p = [Inf, 1000, Inf];

    for r = 1:Nx
        for c = 1:Ny
            if ~mask(r, c)
                continue;
            end

            y_all = double(squeeze(img(r, c, :)));
            y_2p  = y_all(1:4);

            B0 = y_all(5);
            A0 = max(y_all(4) - B0, 1);
            T0 = 50;

            if do_2p
                if use_lsq
                    [p2, resnorm2] = lsqcurvefit(model_2p, [y_all(4), T0], tSL_2p, y_2p, lb_2p, ub_2p, opts);
                else
                    obj2 = @(p) sum((y_2p - model_2p(p, tSL_2p)).^2) + 1e12 * (p(1) < 0 || p(2) < 1 || p(2) > 1000);
                    [p2, resnorm2] = fminsearch(obj2, [y_all(4), T0], opts);
                end
                T1rho_2p(r, c) = p2(2);
                sst2 = sum((y_2p - mean(y_2p)).^2);
                if sst2 > 0, R2_2p(r, c) = 1 - resnorm2 / sst2; end
            end

            if do_3p
                if use_lsq
                    [p3, resnorm3] = lsqcurvefit(model_3p, [A0, T0, B0], tSL_3p, y_all, lb_3p, ub_3p, opts);
                else
                    obj3 = @(p) sum((y_all - model_3p(p, tSL_3p)).^2) + 1e12 * (p(1) < 0 || p(2) < 1 || p(2) > 1000);
                    [p3, resnorm3] = fminsearch(obj3, [A0, T0, B0], opts);
                end
                T1rho_3p(r, c) = p3(2);
                sst3 = sum((y_all - mean(y_all)).^2);
                if sst3 > 0, R2_3p(r, c) = 1 - resnorm3 / sst3; end
            end
        end
    end
end
