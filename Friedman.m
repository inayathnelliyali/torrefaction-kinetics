% ============================================================
%  FRIEDMAN ISOCONVERSIONAL KINETIC ANALYSIS (TGA DATA)
% ============================================================
%  Method:
%    Differential isoconversional method. At each conversion
%    level alpha, ln(dalpha/dt) is plotted against 1/T for all
%    heating rates. The slope gives the apparent activation
%    energy:  slope = -Ea/R.
%
%  Input:
%    An Excel file with TGA data for several heating rates.
%    For each heating rate, three columns are read:
%      Time (s), Weight (mg), Temperature (deg C)
%    Edit inputFile, sheetName, ranges, and heatingRates below
%    to match your own data layout.
%
%  Output:
%    - Excel table of Ea, regression statistics, pre-exponential
%      factor, and thermodynamic parameters (dH, dG, dS) vs alpha
%    - Arrhenius-type regression plot and Ea vs alpha plot (.fig)
% ============================================================
clear; clc; close all;

% ================= FILES (edit for your data) =================
inputFile   = 'your_TGA_data.xlsx';          % Replace with your TGA data file
sheetName   = 'Sheet1';                      % Sheet containing the TGA data
summaryFile = 'Friedman_Results.xlsx';       % Output file for results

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
heatingRates = [10, 20, 30];        % Heating rates (deg C/min), same order as ranges
alpha_vals   = 0.10:0.05:0.80;      % Conversion levels to evaluate
regression_table = [];

% =====================================================
%   STEP 1: RAW DATA PROCESSING + INTERPOLATION
% =====================================================
for i = 1:length(heatingRates)
    fprintf('Processing heating rate: %d C/min...\n', heatingRates(i));

    Temp_C = readmatrix(inputFile, 'Sheet', sheetName, 'Range', ranges{i,1});
    Weight = readmatrix(inputFile, 'Sheet', sheetName, 'Range', ranges{i,2});
    Time_s = readmatrix(inputFile, 'Sheet', sheetName, 'Range', ranges{i,3});

    data = table(Temp_C, Weight, Time_s, 'VariableNames', {'Temperature_C', 'Weight_mg', 'Time_s'});
    data = data(~any(isnan(data{:,:}), 2), :);   % Remove empty rows

    % Conversion: alpha = (m0 - m) / (m0 - mf)
    data.Temperature_K = data.Temperature_C + 273.15;
    m0 = data.Weight_mg(1);
    mf = data.Weight_mg(end);
    data.Conversion_Alpha = (m0 - data.Weight_mg) ./ (m0 - mf);
    data.dadt = gradient(data.Conversion_Alpha, data.Time_s);   % Conversion rate (1/s)

    % Interpolate T, t, and dalpha/dt at the chosen alpha levels
    [Alpha_unique, ia] = unique(data.Conversion_Alpha);
    Temp_unique = data.Temperature_K(ia);
    Time_unique = data.Time_s(ia);
    dadt_unique = data.dadt(ia);

    Temp_interp = interp1(Alpha_unique, Temp_unique, alpha_vals, 'linear', 'extrap');
    Time_interp = interp1(Alpha_unique, Time_unique, alpha_vals, 'linear', 'extrap');
    dadt_interp = interp1(Alpha_unique, dadt_unique, alpha_vals, 'linear', 'extrap');

    epsilon = 1e-12;                         % Avoid log of zero or negative rates
    dadt_interp(dadt_interp <= 0) = epsilon;
    ln_dadt = log(dadt_interp);
    inv_T   = 1 ./ Temp_interp(:);

    t_reg = table(alpha_vals', repmat(heatingRates(i), length(alpha_vals), 1), ...
                  Temp_interp(:), Time_interp(:), ...
                  dadt_interp(:), ln_dadt(:), inv_T, ...
        'VariableNames', {'Alpha', 'Beta', 'Temperature_K', 'Time_s', 'Dalpha_Dt', 'ln_Dalpha_Dt', 'Inv_T'});

    regression_table = [regression_table; t_reg]; %#ok<AGROW>
end

% =====================================================
%   STEP 2: REGRESSION + KINETIC/THERMODYNAMIC PARAMETERS
% =====================================================
E_results = table();
hArr = figure('Name', 'Friedman Regression'); hold on;
colors = lines(length(alpha_vals));

for j = 1:length(alpha_vals)
    alpha_j = alpha_vals(j);
    subset = regression_table(abs(regression_table.Alpha - alpha_j) < 1e-5, :);
    if size(subset, 1) < 2, continue; end

    x = subset.Inv_T;                         % 1/T
    y = subset.ln_Dalpha_Dt;                  % ln(dalpha/dt)
    T_avg = mean(subset.Temperature_K);       % Mean temperature for thermodynamics

    [p, S] = polyfit(x, y, 1);

    % Standard error of the slope
    if S.df > 0
        R_inv = inv(S.R);
        cov_matrix = (R_inv * R_inv') * (S.normr^2 / S.df);
        se_slope = sqrt(cov_matrix(1,1));
    else
        se_slope = NaN;
    end

    % Kinetic parameters
    Ea_Jmol     = -p(1) * R;
    Ea_kJmol    = Ea_Jmol / 1000;
    SE_Ea_kJmol = se_slope * R / 1000;
    A_s1        = exp(p(2));                  % Apparent pre-exponential factor from intercept

    % Thermodynamic parameters (Eyring equations)
    DeltaH_kJmol = (Ea_Jmol - R * T_avg) / 1000;
    DeltaG_kJmol = (Ea_Jmol + R * T_avg * log((kB * T_avg) / (h_planck * A_s1))) / 1000;
    DeltaS_JmolK = (DeltaH_kJmol * 1000 - DeltaG_kJmol * 1000) / T_avg;

    % Goodness of fit
    y_fit = polyval(p, x);
    R_squared = 1 - sum((y - y_fit).^2) / sum((y - mean(y)).^2);

    E_results = [E_results; ...
        table(alpha_j, p(1), se_slope, R_squared, Ea_kJmol, SE_Ea_kJmol, A_s1, ...
              DeltaH_kJmol, DeltaG_kJmol, DeltaS_JmolK)]; %#ok<AGROW>

    plot(x, y, 'o', 'Color', colors(j,:), 'MarkerFaceColor', colors(j,:), 'HandleVisibility', 'off');
    plot(x, y_fit, '-', 'Color', colors(j,:), 'LineWidth', 1.5, 'DisplayName', ['\alpha = ', num2str(alpha_j)]);
end

xlabel('1/T (K^{-1})'); ylabel('ln(d\alpha/dt)');
legend('Location', 'northeastoutside'); grid on; set(gca, 'FontSize', 16);
savefig(hArr, 'Friedman_Regression.fig');

% =====================================================
%   STEP 3: EXPORT RESULTS
% =====================================================
E_results.Properties.VariableNames = ...
    {'Alpha', 'Slope', 'SE_Slope', 'R_squared', 'Activation_E_kJmol', 'SE_Ea_kJmol', ...
     'Pre_Exponential_A', 'Enthalpy_dH_kJmol', 'Gibbs_dG_kJmol', 'Entropy_dS_JmolK'};
writetable(E_results, summaryFile);

% =====================================================
%   STEP 4: Ea vs ALPHA PLOT
% =====================================================
hE = figure('Name', 'Activation Energy vs Conversion');
plot(E_results.Alpha, E_results.Activation_E_kJmol, '-bo', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b');
xlim([0.05 0.85]); ylim([0 500]);
xlabel('\alpha (Conversion)'); ylabel('Activation Energy, E_{\alpha} (kJ/mol)');
grid on; set(gca, 'FontSize', 12);
savefig(hE, 'Friedman_Ea_vs_Alpha.fig');

fprintf('Friedman analysis complete. Results saved to: %s\n', summaryFile);
