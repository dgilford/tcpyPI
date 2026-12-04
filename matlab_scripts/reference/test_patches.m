% Run by test_patches.sh in a directory containing a single patched routine.
args = argv();
stage = sscanf(args{1}, '%d');   % 13a and 13b share the v1.5.0 reference row

% tcpyPI's example (hPa, degC, g/kg) with a cold upper sounding. A level at
% 55 hPa distinguishes the strict cutoffs. The 55/45 tie drops 55 in v1.0.
p = [1000 975 950 925 900 875 850 825 800 775 750 700 650 600 550 500 ...
     450 400 350 300 250 225 200 175 150 125 100 70 60 55 45 20];
t = [28 25 24 23 22 20 19 18 16 15 13 11 8 5 2 -2 -6 -11 -18 -27 -37 ...
     -43 -49 -57 -65 -73 -79 -95 -98 -100 -97 -50];
r = [18 18 16 13 12 11 10 10 9 8 7 4 3 1.7 1.2 1.7 0.7 0.2 0.15 0.10 ...
     0.11 0.08 0.05 0.03 0.014 0.005 0.003 0.002 0.002 0.002 0.002 0.001];

% PMIN, VMAX, TO, LNB. Rows 00/04 are the original routines. Rows 07/09/12
% were checked against the unmodified v1.0/v1.3/v1.5.0 Python tags. Other
% rows pin the intermediate calculations, in patch order.
% Rows 14–20 come from the Python revisions a8c49f6, 28f146a, 6f70936,
% ad631a8, 9ad9a3e, 07bd48f and 0ae479e, respectively.
expected = [
    854.665521508870  96.707171595552  175.15  NaN
    848.005484379165  97.557502745632  175.15  NaN
    839.467149718777  99.803728359741  173.15  NaN
    839.873255080642  99.759888952129  173.15  NaN
    839.873255080642  99.759888952129  173.15   55
    848.436553508737  97.509709293784  175.15   60
    848.437128118213  97.509660482303  175.15   60
    848.437128118213  97.509660482303  175.15   60
    848.464836401417  97.502141873272  175.15   60
    848.464836401417  97.502141873272  175.15   60
    855.178565324025  96.641829650860  175.15   60
    855.178565324025  96.641829650860  175.15   60
    855.178565324025  96.641829650860  175.15   60
    855.178565324025  96.641829650860  175.15   60
    854.353505776069  96.753437191967  175.15   60
    854.353505776069  96.753437191967  175.15   60
    854.353505776069  96.753437191967  175.15   60
    854.349267788693  96.742514688020  175.15   60
    853.494478202224  96.958575175063  175.15   60
    845.727163703431  99.119860876192  173.15   55
    845.730287331075  99.116562624652  173.15   55
];
if stage < 4
    [pm, vm, to, flag] = pcmin(30, 1010, p, t, r);
    lnb = NaN;
else
    [pm, vm, to, lnb, flag] = pcmin(30, 1010, p, t, r);
end
assert([pm vm to lnb], expected(stage+1, :), 1e-9);
assert(flag, 1);

% Restore the published example's upper levels. Its outflow falls between
% pressure levels, so both interpolated outputs can be checked against Python.
release = find([7 9 12 18 20] == stage);
if ~isempty(release)
    published = [
        900.186494054823  82.490084792092  197.167491942121  84.912540289397
        900.203919456005  82.484545588136  197.166613554266  84.916932228672
        902.635827447016  82.171339998654  197.108013642698  85.209931786511
        901.631699561672  82.440115915192  197.130817178054  83.761464649668
        901.633492668307  82.439219497266  197.130784905988  83.761625341130
    ];
    [pm, vm, to, lnb, flag] = pcmin(30, 1010, [p(1:end-5) 70 50], ...
        [t(1:end-5) -73 -64], [r(1:end-5) 0.002 0.002]);
    assert([pm vm to lnb], published(release, :), 1e-9);
    assert(flag, 1);
end

if stage >= 7
    % All Python releases return missing physical outputs at the pressure floor.
    [pm, vm, to, lnb, flag] = pcmin(30, 350, p, t, r);
    assert(all(isnan([pm vm to lnb])));
    if stage < 11
        assert(flag, 0);
    else
        assert(flag, 2);
    end

    % A stable layer has zero parcel CAPE. PI still has a finite pressure and wind.
    p = [1000 975 950 925 49];
    t = 310 * ones(size(p));          % K
    r = 0.001 * ones(size(p));        % kg/kg
    [w, to, lnb, flag] = cape(300, 0.001, 990, t, r, p, 0);
    [pm, vm, pi_to, pi_lnb, pi_flag] = pcmin(6, 1010, p, t-273.15, 1000*r);
    assert(w, 0);
    if stage < 15
        assert([pm vm], [1010 0]);
    elseif stage < 17
        % The boundary-layer parcel does a small amount of work near launch.
        assert([pm vm], [1009.999999973357 0], 1e-10);
    else
        assert([pm vm], [1009.999999973019 0], 1e-10);
    end
    if stage >= 12
        assert(all(isnan([to lnb pi_to pi_lnb])));
        assert([flag pi_flag], [4 1]);
    else
        assert([to lnb pi_to pi_lnb], [310 0 310 0]);
        if stage < 9
            assert([flag pi_flag], [2 2]);
        else
            assert([flag pi_flag], [1 1]);
        end
    end

    % Above every retained level, the fixed parcel search finds no launch index.
    [w, to, lnb, flag] = cape(300, 0.001, 45, t, r, p, 0);
    if stage < 10
        assert([w to lnb flag], [0 310 925 1]);
    else
        assert([w flag], [0 4]);
        assert(all(isnan([to lnb])));
    end

    % v1.0 skips a leading temperature gap. From v1.1 the default rejects it.
    t(1) = NaN;
    [w, to, lnb, flag] = cape(300, 0.001, 990, t, r, p, 0);
    if stage >= 9
        assert(all(isnan([w to lnb])));
        assert(flag, 3);
    else
        assert([w to lnb flag], [0 310 0 2]);
    end
end

% Prescribe buoyancy (density-temperature difference in K) along an unsaturated
% ascent at x = log(PP/P). Sounding levels bracket the launch at x = 0.
function s = unsat_entropy(t, rp, p)
    rd = 287.04; rv = 461.5; cpd = 1005.7; cpv = 1870.0; cl = 2500.0;
    ev = rp * p ./ (rd/rv + rp);
    tc = t - 273.15;
    es = 6.112 * exp(17.67 * tc ./ (243.5 + tc));
    alv = 2.501e6 + (cpv - cl) * tc;
    s = (cpd + rp*cl)*log(t) - rd*log(p - ev) + alv*rp./t - rp*rv*log(ev ./ es);
end

function [w, to, lnb, flag] = dry_parcel(b, stage)
    x = (0:numel(b)-1) * 0.1;
    tp = 300; rp = 1e-5; pp = 1000;
    p = pp * exp(-x);
    rd = 287.04; rv = 461.5; cpd = 1005.7; cpv = 1870.0;
    if stage < 20
        tp_lvl = tp * (p/pp).^(rd/cpd);
    else
        s = unsat_entropy(tp, rp, pp);
        tp_lvl = tp * (p/pp).^((rd + rp*rv)/(cpd + rp*cpv));
        for k = 1:2
            tp_lvl = tp_lvl + (s - unsat_entropy(tp_lvl, rp, p)) .* tp_lvl / (cpd + rp*cpv);
        end
    end
    t = tp_lvl - b * (1+rp)/(1+rp/(rd/rv));
    p(1) = pp * exp(x(2));
    t(1) = 2*t(1) - t(2);   % extend the environment linearly through launch
    p(end+1) = 49;           % excluded by the cutoff
    t(end+1) = t(end);
    [w, to, lnb, flag] = cape(tp, rp, pp, t, rp*ones(size(p)), p, 0);
end

if stage >= 12
    % The two shallow crossings lie below and above JMIN, respectively.
    for zero = [0.05 0.15]
        x = (0:4) * 0.1;
        [w, to, lnb, flag] = dry_parcel(4*(1-x/zero), stage);
        if stage < 15
            assert([w to lnb flag], [0 NaN NaN 4]);
        else
            assert(flag, 1);
            assert(w > 0 && isfinite(to));
            if stage < 17
                assert(lnb < 1000*exp(-(zero-0.05)) && lnb > 1000*exp(-(zero+0.05)));
            else
                % Both launch and outflow use the prescribed log-pressure coordinate.
                assert(lnb, 1000*exp(-zero), 1e-9);
                if stage >= 18
                    % Integral of b(x) = 4*(1-x/zero) from launch to its zero.
                    assert(w, 0.5*287.04*4*zero, 1e-9);
                end
            end
        end
    end
end

if stage >= 12
    % The upper buoyant pocket is reached through enough negative work to
    % cancel its gain. The lower peak wins whenever it exists (patch 16).
    [w, to, lnb, flag] = dry_parcel([4 4 -8 2 -2], stage);
    [w2, to2, lnb2, flag2] = dry_parcel([-8 -8 -2 2 -2], stage);
    if stage < 16
        assert([w flag w2 flag2], [0 1 0 1]);
        assert([to lnb], [to2 lnb2], 1e-9);
        assert(lnb < 1000*exp(-0.3) && lnb > 1000*exp(-0.4));
    else
        assert(flag, 1);
        assert(w > 0 && isfinite(to));
        assert(lnb < 1000*exp(-0.1) && lnb > 1000*exp(-0.2));
        assert([w2 to2 lnb2 flag2], [0 NaN NaN 4]);
    end
end

if stage >= 12
    % Exercise the public PI guards and the parcel status returned to PI.
    p = [1000 900 800 700 500 300 200 100 50];
    t = [28 22 17 10 -5 -32 -50 -70 -56];  % degC
    r = [16 12 9 6 3 1 0.1 0.01 0.001];    % g/kg
    for sst = [NaN 5 101]
        [pm, v, to, lnb, f] = pcmin(sst, 1010, p, t, r);
        assert([pm v to lnb f], [NaN NaN NaN NaN 0]);
    end
    for entry = [-180 101 NaN; 0 0 3]  % invalid or missing temperature, expected PI flag
        tt = t; tt(4) = entry(1);
        [pm, v, to, lnb, f] = pcmin(30, 1010, p, tt, r);
        assert([pm v to lnb f], [NaN NaN NaN NaN entry(2)]);
    end
    fail('pcmin(30, 1010, p, NaN(size(t)), r)', 'No observed temperature');
    [w, to, lnb, f] = cape(198, 0.016, 1000, t+273.15, r/1000, p, 0);
    assert([w to lnb f], [0 NaN NaN 0]);
    [w, to, lnb, f] = cape(300, 0, 1000, t+273.15, r/1000, p, 0);
    assert([w to lnb f], [0 NaN NaN 0]);
    bad_p = p; bad_p([2 3]) = p([3 2]);
    [w, to, lnb, f] = cape(300, 0.016, 1000, t+273.15, r/1000, bad_p, 0);
    assert([w to lnb f], [0 NaN NaN 0]);

    % An unphysically warm 100 hPa level trips the entropy solver's vapour-pressure guard.
    t(8) = 90;
    [w, to, lnb, f] = cape(303.15, 0.021, 1000, t+273.15, r/1000, p, 0);
    assert([w to lnb f], [0 t(1)+273.15 p(1) 2]);
    [pm, v, to, lnb, f] = pcmin(30, 1010, p, t, r);
    assert([pm v to lnb f], [1010 0 t(1)+273.15 p(1) 2]);

    % A hot, moist parcel exhausts the 500 entropy iterations at 950 hPa.
    [w, to, lnb, f] = cape(356, 0.74, 1000, [356 346 320 290], ...
        0.01*ones(1,4), [1000 950 900 50], 0);
    assert([w to lnb f], [0 356 1000 2]);
end

if stage >= 16
    % A buoyant retained top can lose to an earlier crossing or win outright.
    [w1, ~, lnb1, f1] = dry_parcel([4 4 -8 -4 1], stage);
    [w2, ~, lnb2, f2] = dry_parcel([4 4 -8 12 12], stage);
    assert([f1 f2], [1 1]);
    assert(w2 > w1 && w1 > 0);
    assert(lnb1 > 1000*exp(-0.2) && lnb1 < 1000*exp(-0.1));
    assert(lnb2, 1000*exp(-0.4), 1e-9);

    % A shallow, cool column clips the negative pressure term to zero.
    [pm, v, to, lnb, f] = pcmin(10, 1012, [1000 975 950 50], ...
        [12.6 10.2 9.1 -59], [8.1 6.6 6.1 0.003]);
    assert([pm v to lnb f], [1012 0 NaN NaN 1]);
end

if stage >= 18
    % This synthetic supersaturated surface inversion exhausts the 200 PI iterations.
    [pm, v, to, lnb, f] = pcmin(28, 907, [1000 850 700 500 300 200 100 50], ...
        [16 23 3 -36 -71 -85 -63 -86], [30 11.5 3.7 0.5 0 0 0 0]);
    assert([pm v to lnb f], [NaN NaN NaN NaN 2]);
end

if stage >= 20
    % Check exact entropy conservation across a single unsaturated layer [960, 980].
    [w, to, lnb, f] = cape(301.15, 0.014, 980, [220 220 220 220], zeros(1,4), [1000 980 960 49], 0);
    assert([to lnb f], [220 960 1]);
    eps_r = 287.04 / 461.5;
    b0 = 301.15 * (1 + 0.014/eps_r) / 1.014 - 220;
    b1 = 2 * w / (287.04 * log(980/960)) - b0;
    tg_960 = (b1 + 220) * 1.014 / (1 + 0.014/eps_r);
    assert(unsat_entropy(tg_960, 0.014, 960), unsat_entropy(301.15, 0.014, 980), 1e-10);
end

fprintf('PI patch stage %s passed\n', args{1});
