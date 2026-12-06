% ============================================================
%  OZAWA-FLYNN-WALL (OFW) ISOCONVERSIONAL KINETIC ANALYSIS
% ============================================================
%  Method:
%    Integral isoconversional method with Doyle's approximation.
%    At each conversion level alpha, log10(beta) is plotted
%    against 1/T for all heating rates. The slope gives the
%    apparent activation energy:  slope = -0.4567 * Ea/R.
%
%  Input:
%    An Excel file with TGA data for several heating rates.
%    For each heating rate, two columns are read:
%      Weight (mg), Temperature (deg C)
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
intermediateFile = 'OFW_Processed_Data.xlsx';   % Processed data per heating rate
finalOutputFile  = 'OFW_Results.xlsx';          % Output file for results

% ================= CONSTANTS =================
R        = 8.314;       % Universal gas constant (J/mol*K)
kB       = 1.381e-23;   % Boltzmann constant (J/K)
h_planck = 6.626e-34;   % Planck constant (J*s)

% ================= DATA RANGES =================
% One row per heating rate: {Temperature_C, Weight_mg, Time_s}
% (OFW uses only temperature and weight; the time column is not needed)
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
OFW_table     = table(alpha_vals, 'VariableNames', {'Alpha'});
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

% =====================================================
%   STEP 1: RAW DATA PROCESSING + SAVE PROCESSED DATA
% =====================================================
for i = 1:nRates
    Temp_C = readmatrix(inputFile, 'Sheet', sheetName, 'Range', ranges{i,1});
    Weight = readmatrix(inputFile, 'Sheet', sheetName, 'Range', ranges{i,2});

    data = table(Temp_C, Weight, 'VariableNames', {'Temperature_C', 'Weight_mg'});
    data = data(~any(isnan(data{:,:}), 2), :);   % Remove empty rows
    data.Temperature_K = data.Temperature_C + 273.15;

    % Conversion: alpha = (m0 - m) / (m0 - mf)
    m0 = data.Weight_mg(1);
    mf = data.Weight_mg(end);
    data.Conversion_Alpha = (m0 - data.Weight_mg) ./ (m0 - mf);

    writetable(data, intermediateFile, 'Sheet', sheetNames{i});
end
disp('Processed data file created.');

% =====================================================
%   STEP 2: READ PROCESSED DATA + INTERPOLATION
% =====================================================
plot_data     = cell(nAlpha, 1);
temp_avg_data = zeros(nAlpha, nRates);     % Temperature (K) at each alpha and heating rate

for i = 1:nRates
    data = readtable(intermediateFile, 'Sheet', sheetNames{i});
    [Alpha_unique, ia] = unique(data.Conversion_Alpha);
    Temp_unique = data.Temperature_K(ia);
    Temp_interp = interp1(Alpha_unique, Temp_unique, alpha_vals, 'linear', 'extrap');

    One_over_T = 1 ./ Temp_interp;
    log_beta   = log10(heatingRates(i)) * ones(nAlpha, 1);

    OFW_table.(['TempK_', num2str(heatingRates(i))]) = Temp_interp;
    temp_avg_data(:, i) = Temp_interp;
    for j = 1:nAlpha
        plot_data{j}(i, :) = [One_over_T(j), log_beta(j)];
    end
end

% =====================================================
%   STEP 3: REGRESSION + KINETIC/THERMODYNAMIC PARAMETERS
% =====================================================
hReg = figure('Name', 'OFW Regression'); hold on; grid on;
colors = lines(nAlpha);
legendHandles = gobjects(nAlpha,1);
legendEntries = cell(nAlpha,1);

for j = 1:nAlpha
    x = plot_data{j}(:, 1);                  % 1/T
    y = plot_data{j}(:, 2);                  % log10(beta)
    T_avg = mean(temp_avg_data(j, :));       % Mean temperature for thermodynamics

    [p, S] = polyfit(x, y, 1);
    y_fit = polyval(p, x);
    R2 = 1 - sum((y - y_fit).^2) / sum((y - mean(y)).^2);
    SE = sqrt(diag(inv(S.R) * inv(S.R)') .* S.normr.^2 / S.df);

    % Kinetic parameters (Doyle approximation: slope = -0.4567 Ea/R)
    Ea_Jmol  = -p(1) * R / 0.4567;
    Ea_kJmol = Ea_Jmol / 1000;

    % Simplified apparent pre-exponential factor estimate
    A_s1 = (10^p(2) * R * Ea_Jmol) / (R * 1);

    % Thermodynamic parameters (Eyring equations)
    dH = (Ea_Jmol - R * T_avg) / 1000;                                          % kJ/mol
    dG = (Ea_Jmol + R * T_avg * log((kB * T_avg) / (h_planck * A_s1))) / 1000;  % kJ/mol
    dS = (dH * 1000 - dG * 1000) / T_avg;                                       % J/mol*K

    % Store results
    Results_table.Slope(j)              = p(1);
    Results_table.Intercept(j)          = p(2);
    Results_table.R_squared(j)          = R2;
    Results_table.SE_Slope(j)           = SE(1);
    Results_table.RMSE(j)               = sqrt(mean((y - y_fit).^2));
    Results_table.Activation_E_kJmol(j) = Ea_kJmol;
    Results_table.SE_Activation_E(j)    = SE(1) * R / (0.4567 * 1000);
    Results_table.Pre_Exponential_A(j)  = A_s1;
    Results_table.Enthalpy_dH_kJmol(j)  = dH;
    Results_table.Gibbs_dG_kJmol(j)     = dG;
    Results_table.Entropy_dS_JmolK(j)   = dS;

    % Plot
    x_fit = linspace(min(x), max(x), 100);
    plot(x_fit, polyval(p, x_fit), '-', 'Color', colors(j,:), 'LineWidth', 1.5);
    plot(x, y, 'o', 'Color', colors(j,:), 'MarkerFaceColor', colors(j,:));
    legendHandles(j) = plot(nan, nan, '-', 'Color', colors(j,:));
    legendEntries{j} = sprintf('\\alpha = %.2f', alpha_vals(j));
end

xlabel('1/T (K^{-1})'); ylabel('log_{10}(\beta)');
legend(legendHandles, legendEntries, 'Location', 'eastoutside', 'Interpreter', 'tex');
set(gca, 'FontSize', 16); grid on;
savefig(hReg, 'OFW_Regression.fig');

% =====================================================
%   STEP 4: Ea vs ALPHA PLOT
% =====================================================
hEa = figure('Name', 'Activation Energy vs Conversion');
plot(Results_table.Alpha, Results_table.Activation_E_kJmol, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'b');
xlabel('\alpha (Conversion)'); ylabel('Activation Energy, E_{\alpha} (kJ/mol)');
xlim([0 0.90]); ylim([0 500]); yticks(0:50:500);
set(gca, 'FontSize', 14); grid on;
savefig(hEa, 'OFW_Ea_vs_Alpha.fig');

% =====================================================
%   STEP 5: EXPORT RESULTS
% =====================================================
writetable(OFW_table,     finalOutputFile, 'Sheet', 'OFW_Regression_Inputs');
writetable(Results_table, finalOutputFile, 'Sheet', 'OFW_Results');
disp('OFW analysis complete.');
