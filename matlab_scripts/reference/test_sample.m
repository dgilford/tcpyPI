% Check both historical PI routines on soundings from the MERRA2 sample.
references = fileparts(fileparts(mfilename('fullpath')));
addpath(references);
assert(strcmp(hash('sha256', fileread(fullfile(references, 'emanuel_2017_pcmin.m'))), ...
    'b1ad9f87d25d432ad4e2abd14682f130d7c09d4e750e3347e8dd99adce448940'));

% Octave reads this NetCDF-4 file in longitude, latitude, pressure, month order.
sample = load('-hdf5', fullfile(fileparts(references), 'data', 'sample_data.nc'));
atlantic_mdr = [9 15 -50];
sites = [atlantic_mdr; 9 10 130; 1 -15 90; 3 12.5 -80; 9 20 -40];  % month, lat, lon
for site = sites.'
    month = find(sample.month == site(1));
    lat = find(sample.lat == site(2));
    lon = find(sample.lon == site(3));
    i = sub2ind(size(sample.sst), lon, lat, month);
    inputs = {sample.sst(i), sample.msl(i), sample.p, ...
              squeeze(sample.t(lon, lat, :, month)), squeeze(sample.q(lon, lat, :, month))};

    fprintf('Checking month %d, latitude %g, longitude %g\n', site);
    [p, v, to, lnb, flag] = gilford_2016_pcmin(inputs{:});
    assert([p v to lnb], [sample.Pmin(i) sample.Vmax(i) sample.To(i) sample.LNB(i)], 1e-9);
    assert(flag, sample.PI_flag(i));

    % Only Gilford's outputs are archived. Pin Emanuel's Atlantic result separately.
    if isequal(site.', atlantic_mdr)
        [p, v, to, flag] = emanuel_2017_pcmin(inputs{:});
        assert([p v to], [919.934950509407 74.141341864806 197.073864898414], 1e-9);
        assert(flag, 1);
    end
end
