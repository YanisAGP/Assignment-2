clear;
close all;
clc;
makePlots = true;

scriptDir = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(scriptDir, 'GSH-main')));

dataDir = fullfile(scriptDir, 'data');
%% 2.1 Topography data set (MOLA MEGDR) on a 1x1 deg grid
filename = fullfile(dataDir, 'megt90n000cb.img');

resolution = 4;                         % Raw data: 4 pixels per degree (0.25 deg)
grid_deg   = 1;                         % Target resolution: 1x1 deg grid (180 lat x 360 lon)
blk_size   = round(grid_deg * resolution); % 4x4 pixels per 1x1 deg cell

f = fopen(filename, 'r', 'ieee-be');
el4 = fread(f, [360*resolution Inf], 'int16')';
fclose(f);

% Build 1x1 deg grid coordinates (180 latitudes: 89.5:-1:-89.5, 360 longitudes: 0.5:1:359.5)
lon_grid = (grid_deg/2) : grid_deg : (360 - grid_deg/2);              % 0.5:1:359.5 (360 pts)
lat_grid = fliplr((grid_deg/2) : grid_deg : (180 - grid_deg/2)) - 90; % 89.5:-1:-89.5 (180 pts)
expectedSize = [length(lat_grid), length(lon_grid)];                 % [180, 360]

topo_raw  = double(el4);
topo_grid = zeros(expectedSize);

for r = 1:length(lat_grid)
    r_start = (r - 1) * blk_size + 1;
    r_end   = r * blk_size;
    for c = 1:length(lon_grid)
        c_start = (c - 1) * blk_size + 1;
        c_end   = c * blk_size;
        block = topo_raw(r_start:r_end, c_start:c_end);
        topo_grid(r, c) = mean(block(:));
    end
end

aa = 18;
if makePlots
    % parameters controlling output of plot function
    resClimNone  = 'auto';
    resClimFull  = [-500 500];
    resClimSlice = [-500 500];
    cmapTopo     = "parula";
    cmapGrav     = "turbo";
    cmapRes      = "cool";
    cblabelTopo  = 'Topography (km)';
    cblabelDcr   = 'Crustal Thickness (km)';
    cblabelGrav  = 'Gravity Disturbance (mGal)';
    cblabelRes   = 'Residual: Obs - Model (mGal)';
    NoSlice      = "n = 2 - 89";
    Sliced       = "n = 60 - 85";

    plotGravityMap(lon_grid, lat_grid, topo_grid / 1e3, 'Topo', 'MOLA Topography (1\circ \times 1\circ)', ...
        resClimNone, cmapTopo, cblabelTopo, aa);
end

%% 2.2 Observed gravity data set (JGMRO_120G_SHA.TAB) on 1x1 deg grid
tabFile  = fullfile(dataDir, 'jgmro_120g_sha.tab');
fid = fopen(tabFile, 'r');
fgetl(fid); fgetl(fid); % Skip 2 header lines
dataCell = textscan(fid, '%f %f %f %f %f %f', 'Delimiter', ',', 'MultipleDelimsAsOne', true);
fclose(fid);

if isempty(dataCell{1}) || all(isnan(dataCell{2}))
    fid = fopen(tabFile, 'r');
    fgetl(fid); fgetl(fid);
    dataCell = textscan(fid, '%f %f %f %f %f %f');
    fclose(fid);
end

% SH orders
n_vec    = dataCell{1};
m_vec    = dataCell{2};
% SH coefficients C & S
C_vec    = dataCell{3};
S_vec    = dataCell{4};
% Error of SH coefficients
sigC_vec = dataCell{5};
sigS_vec = dataCell{6};

R_m  = 3396.0e3;            % Mars reference radius [m]
GM   = 42828.3742820e9;     % Mars GM [m^3/s^2]
Nmax = 90;                  % Chosen max degree

% Build sc matrix up to Nmax (row n+1 is degree n, col Nmax+1 is order m=0)
sc_grav = zeros(Nmax + 1, 2*Nmax + 1);
for k = 1:length(n_vec)
    n = n_vec(k);
    m = m_vec(k);
    if n <= Nmax
        sc_grav(n + 1, Nmax + 1 + m) = C_vec(k);
        if m > 0
            sc_grav(n + 1, Nmax + 1 - m) = S_vec(k);
        end
    end
end

% Remove C20 (planetary oblateness)
sc_grav(3, Nmax + 1) = 0;

% Convert potential coefficients to radial gravity disturbance [mGal]
sc_dg = zeros(size(sc_grav));
for n = 2:Nmax
    factor = (GM / R_m^2) * (n + 1) * 1e5;
    sc_dg(n + 1, :) = sc_grav(n + 1, :) * factor;
end

% Full observed gravity on 1x1 deg grid
g_obs = GSHS(sc_dg, lon_grid, 90 - lat_grid, Nmax);
g_obs = matchGridSize(g_obs, lon_grid, lat_grid, expectedSize);

% Sliced observed gravity (keeping degrees 60...85 -> zeroing rows 1:60 and 87:91)
sc_dg_sliced = sc_dg;
sc_dg_sliced(1:60, :)  = 0;
sc_dg_sliced(87:91, :) = 0;
g_obs_sliced = GSHS(sc_dg_sliced, lon_grid, 90 - lat_grid, Nmax);
g_obs_sliced = matchGridSize(g_obs_sliced, lon_grid, lat_grid, expectedSize);

if makePlots
    plotGravityMap(lon_grid, lat_grid, g_obs, 'Grav', "Observed Gravity (" + NoSlice + ")", ...
        resClimFull, cmapGrav, cblabelGrav, aa);
end

%% 2.3 Signal vs. Error Degree Variance (why we truncate at degree 90)
deg = 2:120;
dv_signal = zeros(size(deg));
dv_error  = zeros(size(deg));

for ii = 1:length(deg)
    n = deg(ii);
    mask = (n_vec == n);
    dv_signal(ii) = sum(C_vec(mask).^2 + S_vec(mask).^2);
    dv_error(ii)  = sum(sigC_vec(mask).^2 + sigS_vec(mask).^2);
end

if makePlots
    figure('Name', 'n = 90', 'NumberTitle', 'off');
    loglog(deg, sqrt(dv_signal), 'b-', 'LineWidth', 1.5); hold on;
    loglog(deg, sqrt(dv_error),  'r--', 'LineWidth', 1.5);
    xline(90, 'k:', 'L_{max} = 90', 'LineWidth', 1.2);
    xlabel('Spherical Harmonic Degree n');
    ylabel('RMS Degree Amplitude');
    title('Signal Strength vs. Error for every Order n', 'FontSize', aa);
    legend('Signal', 'Error (\sigma)', 'Location', 'southwest');
    grid on;
end

%% 3. Model M1 (Flat Moho) using GSH 2-layer model on 1x1 deg grid
D_cr     = 50e3;            % Reference crustal thickness [m]
rho_c    = 3050;            % Crustal density [kg/m^3]
rho_m    = 3450;            % Reference upper mantle density [kg/m^3]
bot_bnd  = -200e3;          % Bottom boundary [m]
thick_sg = 25e3;            % Vertical segment thickness [m]

moho = -D_cr * ones(expectedSize);

nmax_model = min(89, size(topo_grid, 1) - 1);
lon_lim = [min(lon_grid) max(lon_grid) grid_deg];
lat_lim = [min(lat_grid) max(lat_grid) grid_deg];
height  = 0;

Model_M1 = struct();
Model_M1.number_of_layers = 2;
Model_M1.name             = 'Mars_M1_1x1';
Model_M1.GM               = GM;
Model_M1.Re               = R_m;
Model_M1.geoid            = 'none';
Model_M1.nmax             = nmax_model;

V_Model = segment_2layer_model(topo_grid, moho, bot_bnd, rho_c, rho_m, thick_sg, Model_M1);

% Remove C20 to match observed data
M1_c20 = (V_Model(:, 1) == 2) & (V_Model(:, 2) == 0);
V_Model(M1_c20, 3) = 0;

% Full synthesis (degrees 2..89)
data_full = model_SH_synthesis(lon_lim, lat_lim, height, [2 nmax_model], V_Model, Model_M1);
g_M1 = flipud(-data_full.vec.Z .* 1e5);
g_M1 = matchGridSize(g_M1, lon_grid, lat_grid, expectedSize);

% Sliced model synthesis (degrees 60..85)
V_sliced = V_Model;
rows_to_zero = ismember(V_sliced(:, 1), [1:59, 86:nmax_model]);
V_sliced(rows_to_zero, 3:4) = 0;

data_sliced = model_SH_synthesis(lon_lim, lat_lim, height, [60 85], V_sliced, Model_M1);
g_M1_sliced = flipud(-data_sliced.vec.Z .* 1e5);
g_M1_sliced = matchGridSize(g_M1_sliced, lon_grid, lat_grid, expectedSize);

% Residual maps (Observed minus M1)
g_res        = g_obs - g_M1;
g_res_sliced = g_obs_sliced - g_M1_sliced;

if makePlots
    plotGravityMap(lon_grid, lat_grid, g_M1, 'M1 full', ...
        "M1 Topography only (\rho_c = " + num2str(rho_c, '%.0f') + " kg/m^3, " + NoSlice + ")", ...
        resClimFull, cmapGrav, cblabelGrav, aa);

    plotGravityMap(lon_grid, lat_grid, g_M1_sliced, 'M1 slice', ...
        "M1 Topography only (\rho_c = " + num2str(rho_c, '%.0f') + " kg/m^3, " + Sliced + ")", ...
        resClimSlice, cmapGrav, cblabelGrav, aa);

    plotGravityMap(lon_grid, lat_grid, g_res, 'M1 full res', ...
        "M1 Residual (\rho_c = " + num2str(rho_c, '%.0f') + " kg/m^3, " + NoSlice + ")", ...
        resClimFull, cmapRes, cblabelRes, aa);

    plotGravityMap(lon_grid, lat_grid, g_res_sliced, 'M1 slice res', ...
        "M1 Residual (\rho_c = " + num2str(rho_c, '%.0f') + " kg/m^3, " + Sliced + ")", ...
        resClimSlice, cmapRes, cblabelRes, aa);
end

reportResidualStats('M1', g_res, g_res_sliced);

%% 4. Model M2 (Airy isostasy) using topo2crust and GSH 2-layer model on 1x1 deg grid
D_cr     = 50e3;            % Reference crustal thickness [m]
rho_m    = 3450;            % Reference upper mantle density [kg/m^3]
bot_bnd  = -200e3;          % Bottom boundary [m]
thick_sg = 25e3;            % Vertical segment thickness [m]

Model_M2 = struct();
Model_M2.number_of_layers = 2;
Model_M2.name             = 'Mars_M2_Airy_1x1';
Model_M2.GM               = GM;
Model_M2.Re               = R_m;
Model_M2.geoid            = 'none';
Model_M2.nmax             = nmax_model;

Model_M2.D_c   = D_cr;
Model_M2.rho_c = rho_c;
Model_M2.rho_m = rho_m;
Model_M2.Te    = 0;
Model_M2.E     = 100e9;
Model_M2.v     = 0.25;

[CM_interface_M2, ~, ~] = topo2crust(topo_grid, nmax_model, 'Airy', Model_M2);
CM_interface_M2 = matchGridSize(CM_interface_M2, lon_grid, lat_grid, expectedSize);
moho_M2 = -CM_interface_M2;

V_Model_M2 = segment_2layer_model(topo_grid, moho_M2, bot_bnd, rho_c, rho_m, thick_sg, Model_M2);

M2_c20 = (V_Model_M2(:, 1) == 2) & (V_Model_M2(:, 2) == 0);
V_Model_M2(M2_c20, 3) = 0;

data_full_M2 = model_SH_synthesis(lon_lim, lat_lim, height, [2 nmax_model], V_Model_M2, Model_M2);
g_M2 = flipud(-data_full_M2.vec.Z .* 1e5);
g_M2 = matchGridSize(g_M2, lon_grid, lat_grid, expectedSize);

V_sliced_M2 = V_Model_M2;
rows_to_zero_M2 = ismember(V_sliced_M2(:, 1), [1:59, 86:nmax_model]);
V_sliced_M2(rows_to_zero_M2, 3:4) = 0;

data_sliced_M2 = model_SH_synthesis(lon_lim, lat_lim, height, [60 85], V_sliced_M2, Model_M2);
g_M2_sliced = flipud(-data_sliced_M2.vec.Z .* 1e5);
g_M2_sliced = matchGridSize(g_M2_sliced, lon_grid, lat_grid, expectedSize);

g_res_M2        = g_obs - g_M2;
g_res_M2_sliced = g_obs_sliced - g_M2_sliced;

if makePlots
    plotGravityMap(lon_grid, lat_grid, CM_interface_M2 ./ 1e3, 'M2 Airy', ...
        'M2 Airy Crustal Thickness', resClimNone, cmapTopo, cblabelDcr, aa);

    plotGravityMap(lon_grid, lat_grid, g_M2, 'M2 full', ...
        "M2 Airy (\rho_c = " + num2str(rho_c, '%.0f') + " kg/m^3, " + NoSlice + ")", ...
        resClimFull, cmapGrav, cblabelGrav, aa);

    plotGravityMap(lon_grid, lat_grid, g_M2_sliced, 'M2 slice', ...
        "M2 Airy (\rho_c = " + num2str(rho_c, '%.0f') + " kg/m^3, " + Sliced + ")", ...
        resClimSlice, cmapGrav, cblabelGrav, aa);

    plotGravityMap(lon_grid, lat_grid, g_res_M2, 'M2 full res', ...
        "M2 Residual (\rho_c = " + num2str(rho_c, '%.0f') + " kg/m^3, " + NoSlice + ")", ...
        resClimFull, cmapRes, cblabelRes, aa);

    plotGravityMap(lon_grid, lat_grid, g_res_M2_sliced, 'M2 slice res', ...
        "M2 Residual (\rho_c = " + num2str(rho_c, '%.0f') + " kg/m^3, " + Sliced + ")", ...
        resClimSlice, cmapRes, cblabelRes, aa);
end

reportResidualStats('M2', g_res_M2, g_res_M2_sliced);

%% 5.1 Model M3 (Flexural model: Infinite Plate) using topo2crust and GSH 2-layer model
Te_M3  = 100e3;
E_M3   = 100e9;
nu_M3  = 0.25;

Model_M3 = struct();
Model_M3.number_of_layers = 2;
Model_M3.name             = 'Mars_M3_Flex_1x1';
Model_M3.GM               = GM;
Model_M3.Re               = R_m;
Model_M3.geoid            = 'none';
Model_M3.nmax             = nmax_model;

Model_M3.D_c   = D_cr;
Model_M3.rho_c = rho_c;
Model_M3.rho_m = rho_m;
Model_M3.Te    = Te_M3;
Model_M3.E     = E_M3;
Model_M3.v     = nu_M3;

[CM_interface_M3, ~, ~] = topo2crust(topo_grid, nmax_model, 'Infinite_Plate', Model_M3);
CM_interface_M3 = matchGridSize(CM_interface_M3, lon_grid, lat_grid, expectedSize);
moho_M3 = -CM_interface_M3;

V_Model_M3 = segment_2layer_model(topo_grid, moho_M3, bot_bnd, rho_c, rho_m, thick_sg, Model_M3);

M3_c20 = (V_Model_M3(:, 1) == 2) & (V_Model_M3(:, 2) == 0);
V_Model_M3(M3_c20, 3) = 0;

data_full_M3 = model_SH_synthesis(lon_lim, lat_lim, height, [2 nmax_model], V_Model_M3, Model_M3);
g_M3 = flipud(-data_full_M3.vec.Z .* 1e5);
g_M3 = matchGridSize(g_M3, lon_grid, lat_grid, expectedSize);

V_sliced_M3 = V_Model_M3;
rows_to_zero_M3 = ismember(V_sliced_M3(:, 1), [1:59, 86:nmax_model]);
V_sliced_M3(rows_to_zero_M3, 3:4) = 0;

data_sliced_M3 = model_SH_synthesis(lon_lim, lat_lim, height, [60 85], V_sliced_M3, Model_M3);
g_M3_sliced = flipud(-data_sliced_M3.vec.Z .* 1e5);
g_M3_sliced = matchGridSize(g_M3_sliced, lon_grid, lat_grid, expectedSize);

g_res_M3        = g_obs - g_M3;
g_res_M3_sliced = g_obs_sliced - g_M3_sliced;

%% 5.2 Side-by-Side Comparison (M1 vs M2 vs M3) & Degree Variance / Amplitude Spectrum
mae_M1 = mean(abs(g_res(:)));
rms_M1 = sqrt(mean(g_res(:).^2));

mae_M2 = mean(abs(g_res_M2(:)));
rms_M2 = sqrt(mean(g_res_M2(:).^2));

mae_M3 = mean(abs(g_res_M3(:)));
rms_M3 = sqrt(mean(g_res_M3(:).^2));

disp(['M1 Full -> MAE: ', num2str(mae_M1, '%.1f'), ' mGal | RMS: ', num2str(rms_M1, '%.1f'), ' mGal'])
disp(['M2 Full -> MAE: ', num2str(mae_M2, '%.1f'), ' mGal | RMS: ', num2str(rms_M2, '%.1f'), ' mGal'])
disp(['M3 Full -> MAE: ', num2str(mae_M3, '%.1f'), ' mGal | RMS: ', num2str(rms_M3, '%.1f'), ' mGal'])

deg_comp = 3:nmax_model;
dv_obs = zeros(size(deg_comp));
dv_M1  = zeros(size(deg_comp));
dv_M2  = zeros(size(deg_comp));
dv_M3  = zeros(size(deg_comp));

for ii = 1:length(deg_comp)
    n = deg_comp(ii);

    mask_obs = (n_vec == n);
    dv_obs(ii) = sum(C_vec(mask_obs).^2 + S_vec(mask_obs).^2);

    mask_M1 = (V_Model(:, 1) == n);
    dv_M1(ii) = sum(V_Model(mask_M1, 3).^2 + V_Model(mask_M1, 4).^2);

    mask_M2 = (V_Model_M2(:, 1) == n);
    dv_M2(ii) = sum(V_Model_M2(mask_M2, 3).^2 + V_Model_M2(mask_M2, 4).^2);

    mask_M3 = (V_Model_M3(:, 1) == n);
    dv_M3(ii) = sum(V_Model_M3(mask_M3, 3).^2 + V_Model_M3(mask_M3, 4).^2);
end

if makePlots
    crust_thick_M1 = (topo_grid - moho) ./ 1e3;
    crust_thick_M2 = CM_interface_M2 ./ 1e3;
    crust_thick_M3 = CM_interface_M3 ./ 1e3;

    figure('Name', 'M1 vs M2: Crust & Residuals', 'NumberTitle', 'off');
    tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    nexttile(1);
    imagesc(lon_grid, lat_grid, crust_thick_M1);
    colormap(gca, "parula");
    clim([10 160]);
    ylabel('Latitude (\circ)', 'FontSize', aa);
    title('M1 Crustal Thickness (Flat Moho)', 'FontSize', aa);
    set(gca, 'YDir', 'normal', 'FontSize', aa);

    nexttile(2);
    imagesc(lon_grid, lat_grid, g_res);
    colormap(gca, "cool");
    clim([-800 800]);
    yticklabels('');
    title(['M1 Residual (RMS = ', num2str(rms_M1, '%.0f'), ' mGal)'], 'FontSize', aa);
    set(gca, 'YDir', 'normal', 'FontSize', aa);

    nexttile(3);
    imagesc(lon_grid, lat_grid, crust_thick_M2);
    cc1 = colorbar;
    colormap(gca, "parula");
    clim([10 160]);
    xlabel('Longitude (\circ)', 'FontSize', aa);
    ylabel('Latitude (\circ)', 'FontSize', aa);
    ylabel(cc1, 'Thickness (km)', 'FontSize', aa);
    title('M2 Crustal Thickness (Airy)', 'FontSize', aa);
    set(gca, 'YDir', 'normal', 'FontSize', aa);

    nexttile(4);
    imagesc(lon_grid, lat_grid, g_res_M2);
    cc2 = colorbar;
    colormap(gca, "cool");
    clim([-800 800]);
    xlabel('Longitude (\circ)', 'FontSize', aa);
    yticklabels('');
    ylabel(cc2, 'Residual (mGal)', 'FontSize', aa);
    title(['M2 Residual (RMS = ', num2str(rms_M2, '%.0f'), ' mGal)'], 'FontSize', aa);
    set(gca, 'YDir', 'normal', 'FontSize', aa);

    plotGravityMap(lon_grid, lat_grid, CM_interface_M3 ./ 1e3, 'M3 Crust', ...
        "M3 Flexure (T_e = " + num2str(Te_M3 / 1e3, '%.0f') + " km)", ...
        resClimNone, cmapTopo, cblabelDcr, aa);

    plotGravityMap(lon_grid, lat_grid, g_M3, 'M3 full', ...
        "M3 Flexure Gravity (T_e = " + num2str(Te_M3 / 1e3, '%.0f') + " km, " + NoSlice + ")", ...
        resClimFull, cmapGrav, cblabelGrav, aa);

    plotGravityMap(lon_grid, lat_grid, g_M3_sliced, 'M3 slice', ...
        "M3 Flexure Gravity (T_e = " + num2str(Te_M3 / 1e3, '%.0f') + " km, " + Sliced + ")", ...
        resClimSlice, cmapGrav, cblabelGrav, aa);

    plotGravityMap(lon_grid, lat_grid, g_res_M3, 'M3 full res', ...
        "M3 Residual (T_e = " + num2str(Te_M3 / 1e3, '%.0f') + " km, " + NoSlice + ")", ...
        resClimFull, cmapRes, cblabelRes, aa);

    plotGravityMap(lon_grid, lat_grid, g_res_M3_sliced, 'M3 slice res', ...
        "M3 Residual (T_e = " + num2str(Te_M3 / 1e3, '%.0f') + " km, " + Sliced + ")", ...
        resClimSlice, cmapRes, cblabelRes, aa);

    figure('Name', 'Spectrum M1, M2 & M3', 'NumberTitle', 'off');
    loglog(deg_comp, dv_obs, 'k-',   'LineWidth', 1.8); hold on;
    loglog(deg_comp, dv_M1,  'r--',  'LineWidth', 1.5);
    loglog(deg_comp, dv_M2,  'b--.', 'LineWidth', 1.5);
    loglog(deg_comp, dv_M3,  'm--',  'LineWidth', 1.5);
    xlim([3 90]);
    ylim([1e-15 1e-8]);
    xlabel('Spherical Harmonic Degree n', 'FontSize', aa);
    ylabel('Degree Variance \sigma_n^2', 'FontSize', aa);
    title("Degree Variance (" + NoSlice + ")", 'FontSize', aa);
    legend('Observed (MRO120G)', 'M1 (Topography-only)', 'M2 (Airy)', ...
        ['M3 Flexure (T_e = ', num2str(Te_M3 / 1e3, '%.0f'), ' km)'], 'Location', 'southwest');
    grid on;
    grid minor;
    set(gca, 'FontSize', aa, 'Box', 'on');
end

reportResidualStats('M3', g_res_M3, g_res_M3_sliced);

%% 5.3 Six-Tile Comparison (M1, M2, M3 Rows: Crustal Thickness vs. Residual)
if makePlots
    aa = 12;
    crust_M1 = (topo_grid - moho) ./ 1e3;
    crust_M2 = CM_interface_M2 ./ 1e3;
    crust_M3 = CM_interface_M3 ./ 1e3;

    crusts    = {crust_M1, crust_M2, crust_M3};
    resids    = {g_res, g_res_M2, g_res_M3};
    rmsVals   = [rms_M1, rms_M2, rms_M3];
    modelTags = {'M1 (Flat Moho)', 'M2 (Airy)', 'M3 (Flexure)'};

    crustClim = [10 160];
    resClim   = [-800 800];

    figure('Name', 'M1, M2 & M3: Crustal Thickness & Residuals', 'NumberTitle', 'off');
    tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    for rIdx = 1:3
        axC = nexttile;
        imagesc(lon_grid, lat_grid, crusts{rIdx});
        colormap(axC, "parula");
        clim(axC, crustClim);
        pbaspect(axC, [2 1 1]);
        if rIdx == 3
            xlabel('Longitude (\circ)', 'FontSize', aa);
            cbC = colorbar(axC);
            ylabel(cbC, 'Thickness (km)', 'FontSize', aa);
        else
            xticklabels('');
        end
        ylabel('Latitude (\circ)', 'FontSize', aa);
        title([modelTags{rIdx}, ' Crustal Thickness'], 'FontSize', aa);
        set(axC, 'YDir', 'normal', 'FontSize', aa);

        axR = nexttile;
        imagesc(lon_grid, lat_grid, resids{rIdx});
        colormap(axR, "cool");
        clim(axR, resClim);
        pbaspect(axR, [2 1 1]);
        if rIdx == 3
            xlabel('Longitude (\circ)', 'FontSize', aa);
            cbR = colorbar(axR);
            ylabel(cbR, 'Residual (mGal)', 'FontSize', aa);
        else
            xticklabels('');
        end
        yticklabels('');
        title(sprintf('M%d Residual (RMS = %.0f mGal)', rIdx, rmsVals(rIdx)), 'FontSize', aa);
        set(axR, 'YDir', 'normal', 'FontSize', aa);
    end
end

%% 5.4 Compact Crustal Density Sweep (2600 - 3200 kg/m^3)
rho_sweep = 2600:50:3200;
mohos     = {moho, moho_M2, moho_M3};
bases     = {Model_M1, Model_M2, Model_M3};
bot_sweep = -200e3;
rms_sweep = zeros(3, numel(rho_sweep));

for mIdx = 1:3
    for k = 1:numel(rho_sweep)
        rms_sweep(mIdx, k) = evalRhoRMS(rho_sweep(k), mohos{mIdx}, bases{mIdx}, ...
            topo_grid, bot_sweep, rho_m, thick_sg, lon_lim, lat_lim, height, nmax_model, g_obs);
    end
end

[min_rms, min_idx] = min(rms_sweep, [], 2);
opt_rho = rho_sweep(min_idx);

if makePlots
    figure('Name', 'Optimal Crustal Density Sweep', 'NumberTitle', 'off');
    styles = {'r-o', 'b-s', 'm-^'};
    legStr = strings(1, 3);
    hold on;
    for mIdx = 1:3
        plot(rho_sweep, rms_sweep(mIdx, :), styles{mIdx}, 'LineWidth', 1.6, 'MarkerSize', 6);
        plot(opt_rho(mIdx), min_rms(mIdx), 'MarkerSize', 11, 'LineWidth', 2);
        legStr(mIdx) = sprintf('M%d (min: %d kg/m^3)', mIdx, opt_rho(mIdx));
    end
    hold off; 
    xlim([2600 3200]); 
    grid on;
    xlabel('Crustal Density \rho_c (kg/m^3)', 'FontSize', aa);
    ylabel('RMS Gravity Residual (mGal)', 'FontSize', aa);
    title('RMS Residual vs. Crustal Density (M1, M2, M3)', 'FontSize', aa);
    legend(legStr, 'Location', 'best'); 
    set(gca, 'FontSize', aa, 'Box', 'on');
end

function rmsVal = evalRhoRMS(rhoTry, mohoGrid, baseModel, topoGrid, botBnd, rhoM, thickSg, lonLim, latLim, hVal, nMax, gObs)
baseModel.rho_c = rhoTry;
V = segment_2layer_model(topoGrid, mohoGrid, botBnd, rhoTry, rhoM, thickSg, baseModel);
V((V(:, 1) == 2) & (V(:, 2) == 0), 3) = 0;
simData = model_SH_synthesis(lonLim, latLim, hVal, [2 nMax], V, baseModel);
gPred = flipud(-simData.vec.Z .* 1e5);
rmsVal = sqrt(mean((gObs(:) - gPred(:)).^2));
end

%% Printed Summary Table: MAE & RMS for M1, M2, and M3
mae_M1_full  = mean(abs(g_res(:)));
rms_M1_full  = sqrt(mean(g_res(:).^2));
mae_M1_slice = mean(abs(g_res_sliced(:)));
rms_M1_slice = sqrt(mean(g_res_sliced(:).^2));

mae_M2_full  = mean(abs(g_res_M2(:)));
rms_M2_full  = sqrt(mean(g_res_M2(:).^2));
mae_M2_slice = mean(abs(g_res_M2_sliced(:)));
rms_M2_slice = sqrt(mean(g_res_M2_sliced(:).^2));

mae_M3_full  = mean(abs(g_res_M3(:)));
rms_M3_full  = sqrt(mean(g_res_M3(:).^2));
mae_M3_slice = mean(abs(g_res_M3_sliced(:)));
rms_M3_slice = sqrt(mean(g_res_M3_sliced(:).^2));

fprintf('\n%-10s | %-12s | %-12s | %-14s | %-14s\n', ...
    'Model', 'MAE (mGal)', 'RMS (mGal)', 'MAE Slc (mGal)', 'RMS Slc (mGal)');
fprintf('%s\n', repmat('-', 1, 74));
fprintf('%-10s | %12.2f | %12.2f | %14.2f | %14.2f\n', ...
    'M1', mae_M1_full, rms_M1_full, mae_M1_slice, rms_M1_slice);
fprintf('%-10s | %12.2f | %12.2f | %14.2f | %14.2f\n', ...
    'M2', mae_M2_full, rms_M2_full, mae_M2_slice, rms_M2_slice);
fprintf('%-10s | %12.2f | %12.2f | %14.2f | %14.2f\n', ...
    'M3', mae_M3_full, rms_M3_full, mae_M3_slice, rms_M3_slice);
fprintf('%s\n\n', repmat('-', 1, 74));

% -------------------- functions ------------------------------------------

function gridOut = matchGridSize(gridIn, lonTarget, latTarget, expectedSize)
% Ensures gridIn matches expectedSize [nLat, nLon] with north-to-south latTarget.
    if isequal(size(gridIn), expectedSize)
        gridOut = gridIn;
        return;
    end
    if isequal(size(gridIn), fliplr(expectedSize))
        gridOut = gridIn.';
        return;
    end

    lonSrc = linspace(min(lonTarget), max(lonTarget), size(gridIn, 2));
    latSrc = linspace(max(latTarget), min(latTarget), size(gridIn, 1));
    [lonSrcGrid, latSrcGrid] = meshgrid(lonSrc, latSrc);
    [lonDstGrid, latDstGrid] = meshgrid(lonTarget, latTarget);
    gridOut = interp2(lonSrcGrid, latSrcGrid, double(gridIn), lonDstGrid, latDstGrid, 'linear');
end

function plotGravityMap(lon, lat, resGrid, figStr, titleStr, climRange, cmapName, cblabel, fontSize)
% Plots a 2D gravity/topography/crustal map with consistent styling.
    figure('Name', figStr, 'NumberTitle', 'off');
    imagesc(lon, lat, resGrid);
    cb = colorbar;
    colormap(gca, cmapName);
    if ischar(climRange) || isstring(climRange)
        clim(gca, char(climRange));
    elseif ~isempty(climRange)
        clim(gca, climRange);
    end
    xlabel('Longitude (\circ)', 'FontSize', fontSize);
    ylabel('Latitude (\circ)', 'FontSize', fontSize);
    ylabel(cb, cblabel, 'FontSize', fontSize);
    title(titleStr, 'FontSize', fontSize);
    set(gca, 'YDir', 'normal', 'FontSize', fontSize);
end

function stats = reportResidualStats(modelName, resFull, resSliced)
% Computes and prints full and sliced residual metrics.
    stats = struct();

    stats.max_full      = max(resFull(:));
    stats.abs_sum_full  = sum(abs(resFull(:)));
    stats.mean_abs_full = mean(abs(resFull(:)));
    stats.rms_full      = sqrt(mean(resFull(:).^2));

    stats.max_sliced      = max(resSliced(:));
    stats.abs_sum_sliced  = sum(abs(resSliced(:)));
    stats.mean_abs_sliced = mean(abs(resSliced(:)));
    stats.rms_sliced      = sqrt(mean(resSliced(:).^2));

    fprintf('\n--- %s Residual Summary ---\n', modelName);
    fprintf('This is the max %s Residual: %g\n', modelName, stats.max_full);
    fprintf('This is the max sliced %s Residual: %g\n', modelName, stats.max_sliced);
    fprintf('This is the total %s Residual: %g\n', modelName, stats.abs_sum_full);
    fprintf('This is the total sliced %s Residual: %g\n', modelName, stats.abs_sum_sliced);
    fprintf('This is the mean abs %s Residual: %g\n', modelName, stats.mean_abs_full);
    fprintf('This is the mean abs sliced %s Residual: %g\n', modelName, stats.mean_abs_sliced);
    fprintf('This is the RMS %s Residual: %g\n', modelName, stats.rms_full);
    fprintf('This is the RMS sliced %s Residual: %g\n', modelName, stats.rms_sliced);
end