% ============================================================
%  KISSINGER-AKAHIRA-SUNOSE (KAS) ISOCONVERSIONAL KINETIC ANALYSIS
% ============================================================
%  Method:
%    Integral isoconversional method. At each conversion level
%    alpha, ln(beta/T^2) is plotted against 1/T for all heating
%    rates. The slope gives the apparent activation energy:
%    slope = -Ea/R.
%
%  Input:
%    An Excel file with TGA data for several heating rates.
%    For each heating rate, three columns are read:
%      Time (s), Weight (mg), Temperature (deg C)
%    Edit inputFile, sheetName, ranges, and heatingRates below
%    to match your own data layout.
%
%  Output:
%    - Intermediate Excel file with processed data per heating rate
%    - Excel table of Ea, regression statistics, pre-exponential
%      factor, and thermodynamic parameters (dH, dG, dS) vs alpha
%    - Regression plot and Ea vs alpha plot (.fig)
% ============================================================
clear; clc; close all;

% ================= FILES (edit for your data) =================
inputFile        = 'your_TGA_data.xlsx';        % Replace with your TGA data file
sheetName        = 'Sheet1';                    % Sheet containing the TGA data
intermediateFile = 'KAS_Processed_Data.xlsx';   % Processed data per heating rate
finalOutputFile  = 'KAS_Results.xlsx';          % Output file for results

% ================= CONSTANTS =================
R        = 8.314;       % Universal gas constant (J/mol*K)
kB       = 1.381e-23;   % Boltzmann constant (J/K)
h_planck = 6.626e-34;   % Planck constant (J*s)

% ================= DATA RANGES =================
% One row per heating rate: {Temperature_C, Weight_mg, Time_s}
ranges = {
    'C4:C3600', 'B4:B3600', 'A4:A3600';
    'G4:G3600', 'F4:F3600', 'E4:E3600';
    'K4:K3600', 'J4:J3600', 'I4:I3600'
};
heatingRates = [10, 20, 30];               % Heating rates (deg C/min), same order as ranges
nRates       = length(heatingRates);
sheetNames   = arrayfun(@(b) sprintf('Beta_%d', b), heatingRates, 'UniformOutput', false);
alpha_vals   = (0.10:0.05:0.80)';          % Conversion levels to evaluate
nAlpha       = length(alpha_vals);

% ================= INITIALIZE TABLES =================
KAS_table     = table(alpha_vals, 'VariableNames', {'Alpha'});
Results_table = table(alpha_vals, 'VariableNames', {'Alpha'});

% Regression statistics
Results_table.Slope              = zeros(nAlpha,1);
Results_table.Intercept          = zeros(nAlpha,1);
Results_table.R_squared          = zeros(nAlpha,1);
Results_table.SE_Slope           = zeros(nAlpha,1);
Results_table.RMSE               = zeros(nAlpha,1);
Results_table.Activation_E_kJmol = zeros(nAlpha,1);
Results_table.SE_Activation_E    = zeros(nAlpha,1);

% Thermodynamic parameters
Results_table.Pre_Exponential_A  = zeros(nAlpha,1);
Results_table.Enthalpy_dH_kJmol  = zeros(nAlpha,1);
Results_table.Gibbs_dG_kJmol     = zeros(nAlpha,1);
Results_table.Entropy_dS_JmolK   = zeros(nAlpha,1);

PeakTemps = zeros(nRates, 1);

% =====================================================
%   STEP 1: RAW DATA PROCESSING + PEAK TEMPERATURE
% =====================================================
for i = 1:nRates
    Temp_C = readmatrix(inputFile, 'Sheet', sheetName, 'Range', ranges{i,1});
    Weight = readmatrix(inputFile, 'Sheet', sheetName, 'Range', ranges{i,2});
    Time_s = readmatrix(inputFile, 'Sheet', sheetName, 'Range', ranges{i,3});

    data = table(Temp_C, Weight, Time_s, 'VariableNames', {'Temp_C', 'Weight_mg', 'Time_s'});
    data = data(~any(isnan(data{:,:}), 2), :);   % Remove empty rows
    data.Temp_K = data.Temp_C + 273.15;

    % Conversion: alpha = (m0 - m) / (m0 - mf)
    m0 = data.Weight_mg(1);
    mf = data.Weight_mg(end);
    data.Alpha = (m0 - data.Weight_mg) ./ (m0 - mf);

    % Peak temperature (maximum mass-loss rate, DTG peak)
    dtg = abs(gradient(data.Weight_mg, data.Time_s));
    [~, maxIdx] = max(dtg);
    PeakTemps(i) = data.Temp_K(maxIdx);

    writetable(data, intermediateFile, 'Sheet', sheetNames{i});
end

% Mean peak temperature across heating rates (used for dG and dS)
T_peak_avg = mean(PeakTemps);

% =====================================================
%   STEP 2: READ PROCESSED DATA + INTERPOLATION
% =====================================================
T_mat = zeros(nAlpha, nRates);     % Temperature (K) at each alpha and heating rate
for i = 1:nRates
    data = readtable(intermediateFile, 'Sheet', sheetNames{i});
    [A_uniq, ia] = unique(data.Alpha);
    T_uniq   = data.Temp_K(ia);
    T_interp = interp1(A_uniq, T_uniq, alpha_vals, 'linear', 'extrap');
    T_mat(:, i) = T_interp;

    rateTag = num2str(heatingRates(i));
    KAS_table.(['TempK_', rateTag])           = T_interp;
    KAS_table.(['One_over_T_', rateTag])      = 1 ./ T_interp;
    KAS_table.(['ln_Beta_over_T2_', rateTag]) = log(heatingRates(i) ./ (T_interp.^2));
end

% =====================================================
%   STEP 3: REGRESSION + KINETIC/THERMODYNAMIC PARAMETERS
% =====================================================
hReg = figure('Name', 'KAS Regression'); hold on; grid on;
colors = lines(nAlpha);
legendHandles = gobjects(nAlpha,1);
legendEntries = cell(nAlpha,1);

for i = 1:nAlpha
    % x = 1/T, y = ln(beta/T^2)
    x = 1 ./ T_mat(i, :);
    y = log(heatingRates ./ (T_mat(i, :).^2));
    T_alpha_avg = mean(T_mat(i, :));

    % Linear fit
    [p, S] = polyfit(x, y, 1);
    y_fit = polyval(p, x);

    % Regression statistics
    residuals = y - y_fit;
    R_squared = 1 - sum(residuals.^2) / sum((y - mean(y)).^2);
    RMSE_val  = sqrt(mean(residuals.^2));
    SE        = sqrt(diag(inv(S.R) * inv(S.R)') .* S.normr.^2 / S.df);
    SE_slope  = SE(1);

    % Kinetic parameters
    Ea_Jmol = -p(1) * R;
    A_s1    = (exp(p(2)) * Ea_Jmol) / R;          % Apparent pre-exponential factor

    % Thermodynamic parameters (Eyring equations)
    DeltaH = (Ea_Jmol - R * T_alpha_avg) / 1000;                                             % kJ/mol
    DeltaG = (Ea_Jmol + R * T_peak_avg * log((kB * T_peak_avg) / (h_planck * A_s1))) / 1000;  % kJ/mol
    DeltaS = (DeltaH * 1000 - DeltaG * 1000) / T_peak_avg;                                    % J/mol*K

    % Store results
    Results_table.Slope(i)              = p(1);
    Results_table.Intercept(i)          = p(2);
    Results_table.R_squared(i)          = R_squared;
    Results_table.SE_Slope(i)           = SE_slope;
    Results_table.RMSE(i)               = RMSE_val;
    Results_table.Activation_E_kJmol(i) = Ea_Jmol / 1000;
    Results_table.SE_Activation_E(i)    = (SE_slope * R) / 1000;
    Results_table.Pre_Exponential_A(i)  = A_s1;
    Results_table.Enthalpy_dH_kJmol(i)  = DeltaH;
    Results_table.Gibbs_dG_kJmol(i)     = DeltaG;
    Results_table.Entropy_dS_JmolK(i)   = DeltaS;

    % Plot
    x_plot = linspace(min(x), max(x), 100);
    plot(x_plot, polyval(p, x_plot), '-', 'Color', colors(i,:), 'LineWidth', 1.5);
    plot(x, y, 'o', 'Color', colors(i,:), 'MarkerFaceColor', colors(i,:));
    legendHandles(i) = plot(nan, nan, '-', 'Color', colors(i,:));
    legendEntries{i} = ['\alpha = ', num2str(alpha_vals(i))];
end

xlabel('1/T (K^{-1})'); ylabel('ln(\beta/T^2)');
legend(legendHandles, legendEntries, 'Location', 'eastoutside');
set(gca, 'FontSize', 16);
savefig(hReg, 'KAS_Regression.fig');

% =====================================================
%   STEP 4: Ea vs ALPHA PLOT
% =====================================================
hEa = figure('Name', 'Activation Energy vs Conversion');
plot(Results_table.Alpha, Results_table.Activation_E_kJmol, '-bo', 'LineWidth', 2, 'MarkerFaceColor', 'b');
xlabel('\alpha (Conversion)'); ylabel('Activation Energy, E_{\alpha} (kJ/mol)');
grid on; set(gca, 'FontSize', 12); xlim([0.05 0.85]); ylim([0 500]);
savefig(hEa, 'KAS_Ea_vs_Alpha.fig');

% =====================================================
%   STEP 5: EXPORT RESULTS
% =====================================================
writetable(KAS_table,     finalOutputFile, 'Sheet', 'KAS_Regression_Inputs');
writetable(Results_table, finalOutputFile, 'Sheet', 'KAS_Results');
fprintf('KAS analysis complete. Mean peak temperature used for dG and dS: %.2f K\n', T_peak_avg);
