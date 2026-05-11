% psindo_lactoseE_sim
% Stomach + Proximal Small Intestine (458 CSTR segments) lactose→GOS model
% States are amounts [mmol].

clear; clc;

%% - Parameters 
N              = 458;          % number of PSI segments
phi            = 0.30;         % TG/H ratio (fraction of lactose-processing that makes GOS)

% Time 
tspan          = [0 600];      % min

% Stomach (C1: peripheral)
Lst0_mmol      = 1753;           % bolus amount at t=0 (mmol)
Vst_mL         = 1500;         % mL
taust_min      = 90;           % min
Kout_st        = 1/taust_min;  % min^-1
Kabs_st        = 0;            % min^-1 (no stomach absorption)
Iin_st_func    = @(t) 0;       % mmol/min (no ongoing feed after bolus)

% PSI (C2: main) volumes & flow
Vpsi_mL        = 342;                  % total PSI working volume (mL)
Vseg_mL        = Vpsi_mL / N;          % per-segment volume (mL) ~ 0.7467 mL
taupsi_min     = 180;                  % total PSI transit time (min)
Kadv           = N / taupsi_min;       % min^-1 (segmental advective rate = K_in) ≈ 2.5444

% PSI absorption
Kabs_lac       = 0.0;          % min^-1 (lactose itself is not absorbed efficiently pre-hydrolysis)
Kabs_gos       = 0.0;          % min^-1 (no GOS absorption)

% PSI enzyme kinetics (β-galactosidase on lactose; Michaelis–Menten)
% Literature WT BgaD-D (Yin et al., 2017): kcat ≈ 199.8 s^-1, Km ≈ 112.9 mM
kcat_s         = 199.8;                     % s^-1
kcat_min       = kcat_s * 60;               % min^-1
E_tot_mM       = 0.00265;                   % mmol/L (== mM)  <-- adjust to your enzyme level
Km_mM          = 112.9;                     % mM
Vmax_mM_per_min= kcat_min * E_tot_mM;       % mmol/(L*min)

% Stomach enzyme terms are zero by spec (no conversion in stomach):
E_tot_st_mM    = 0;
Km_st_mM       = 0; 
kcat_st_min    = 0; 
Vmax_st        = 0;

%%  Index map
% y = [ Lst ,  L(1..N) ,  GOS(1..N) ]     (all in mmol)
idx.Lst  = 1;
idx.L    = 2:(1+N);
idx.GOS  = (2+N):(1+2*N);

% Initial conditions
y0               = zeros(1 + 2*N,1);
y0(idx.Lst)      = Lst0_mmol;  % stomach bolus
% PSI lactose & GOS start at 0 mmol

% Pack parameters 
p.N               = N;
p.phi             = phi;

% Volumes (convert mL→L for concentration)
p.Vst_L           = Vst_mL  / 1000;   % L
p.Vseg_L          = Vseg_mL / 1000;   % L

% Stomach rates
p.Kout_st         = Kout_st;
p.Kabs_st         = Kabs_st;
p.Iin_st_func     = Iin_st_func;

% PSI transport/absorption
p.Kadv            = Kadv;
p.Kabs_lac        = Kabs_lac;
p.Kabs_gos        = Kabs_gos;

% Enzyme kinetics (PSI)
p.Km_mM           = Km_mM;
p.Vmax_mM_per_min = Vmax_mM_per_min;

% Enzyme kinetics (stomach; zeroed)
p.Km_st_mM        = Km_st_mM;
p.Vmax_st_mM_per_min = Vmax_st;

%% ---------------- Solver options ----------------
opts = odeset('RelTol',1e-8,'AbsTol',1e-10, ...
              'NonNegative', 1:(1+2*N), ...
              'MaxStep',0.5);  % small steps help with sharp fronts

%% ---------------- Solve ----------------
[t,y] = ode15s(@(t,y) rhs_psindo_lac(t,y,p,idx), tspan, y0, opts);

Lst  = y(:, idx.Lst);
Lpsi = y(:, idx.L);
GOS  = y(:, idx.GOS);

% Aggregates for quick viewing
Lpsi_tot = sum(Lpsi, 2);     % mmol
GOS_tot  = sum(GOS,  2);     % mmol

%% ---------------- Plots ----------------
figure; 
plot(t, Lst, 'LineWidth',1.5);
xlabel('Time (min)'); ylabel('L_{st} (mmol)');
title('Stomach lactose amount');

figure;
plot(t, Lpsi_tot, 'LineWidth',1.5);
xlabel('Time (min)'); ylabel('\Sigma L_{PSI} (mmol)');
title('Total PSI lactose');

figure;
plot(t, GOS_tot, 'LineWidth',1.5);
xlabel('Time (min)'); ylabel('\Sigma GOS_{PSI} (mmol)');
title('Total PSI GOS');

% Representative segment profiles
pick = [1, 25, 150, 300, 458];
figure; 
plot(t, Lpsi(:,pick), 'LineWidth',1.25);
xlabel('Time (min)'); ylabel('Lactose_{seg} (mmol)');
title('Lactose in selected PSI segments');
legend("1","25","150","300","458",'Location','best');

figure; 
plot(t, GOS(:,pick), 'LineWidth',1.25);
xlabel('Time (min)'); ylabel('GOS_{seg} (mmol)');
title('GOS in selected PSI segments');
legend("1","25","150","300","458",'Location','best');

%% ===== One-page poster PDF with last five figures (axes labels + titles preserved) =====
% This script:
%  - Collects the last up-to-5 open figures
%  - Copies each figure's *main axes* so XLabel, YLabel, Title, ticks, and legend are preserved
%  - Arranges them on ONE page (2x3 grid; 1 blank tile)
%  - Exports a single vector PDF to Poster_Figures/

outDir = fullfile(pwd, 'Poster_Figures');
if ~exist(outDir, 'dir'); mkdir(outDir); end

% File base name based on script (fallback to 'session' if run from Command Window)
try
    baseName = mfilename; if isempty(baseName), baseName = 'session'; end
catch
    baseName = 'session';
end

% --- Collect the last up-to-5 visible figures ---
figs = findall(0,'Type','figure','Visible','on');
if isempty(figs)
    error('No open figures found. Run this AFTER you generate your plots.');
end
[~,ord] = sort([figs.Number]); figs = figs(ord);
figs = figs(max(1,numel(figs)-4):numel(figs));   % last up-to-5

% --- Create one-page canvas (Letter landscape; change to A4 if needed) ---
pageW = 11; pageH = 8.5;  % inches; A4 landscape would be [11.69 8.27]
F = figure('Color','w','Units','inches','Position',[0 0 pageW pageH]);
tlo = tiledlayout(F, 2, 3, 'TileSpacing','compact', 'Padding','compact');
title(tlo, sprintf('%s — Poster Figures (One Page)', baseName), ...
      'FontWeight','bold','FontSize',12);

% --- Helper to pick main axes (largest on-screen area) ---
pickMainAxes = @(hFig) localPickMainAxes(hFig);

% --- Copy each figure's MAIN AXES into a tile (preserves axes labels + title) ---
for k = 1:numel(figs)
    % Reserve tile k, then remove placeholder so we can insert a full axes object
    axPlace = nexttile(tlo, k); delete(axPlace);

    axSrc = pickMainAxes(figs(k));
    if isempty(axSrc)
        % No axes found -> blank tile with note
        axBlank = axes('Parent', tlo); axBlank.Layout.Tile = k; axis(axBlank,'off');
        title(axBlank, '(no axes found)'); %#ok<TNMLP>
        continue;
    end

    % Copy the ENTIRE axes (keeps XLabel, YLabel, Title, ticks, scales, etc.)
    axNew = copyobj(axSrc, F);
    axNew.Parent = tlo;            % parent into tiledlayout
    axNew.Layout.Tile = k;         % attach to this tile

    % Optional: poster-friendly styling
    set(axNew, 'FontSize', 12, 'LineWidth', 1.25);

    % Try to reconstruct legend (if the source figure had one)
    try
        lgSrc = findobj(figs(k), 'Type','legend');
        if ~isempty(lgSrc)
            ch = findobj(axNew, '-property','DisplayName');
            names = string(get(ch,'DisplayName')); names = names(names~="");
            if ~isempty(names)
                legend(axNew, names, 'Location','best','Box','off');
            else
                legend(axNew, 'show', 'Location','best','Box','off');
            end
        end
    catch
        % if legend reconstruction fails, skip
    end
end

% Fill any remaining tiles (2x3 grid => 6 tiles total)
for r = (numel(figs)+1):6
    ax = nexttile(tlo, r); axis(ax,'off');
end

drawnow; % ensure rendering before export

% --- Export a single-page VECTOR PDF (perfect for posters/PowerPoint) ---
outPDF = fullfile(outDir, sprintf('%s_onepage_poster.pdf', baseName));
exportgraphics(F, outPDF, 'ContentType', 'vector', 'Resolution', 300);
fprintf('Saved one-page poster PDF with axes labels + plot titles: %s\n', outPDF);

%% ======================= Helper Function =======================
function axMain = localPickMainAxes(hFig)
% Return the axes with the largest on-screen area (ignores legends/colorbars)
    axs = findobj(hFig, 'Type','axes', '-not', 'Tag','legend', '-not', 'Tag','Colorbar');
    if isempty(axs), axMain = []; return; end
    try
        prevUnits = get(axs, 'Units'); if ~iscell(prevUnits), prevUnits = {prevUnits}; end
        set(axs, 'Units','pixels');
        pos = cell2mat(get(axs,'Position'));  % Nx4 rectangles
        area = pos(:,3).*pos(:,4);
        [~,iMax] = max(area);
        axMain = axs(iMax);
        for i = 1:numel(axs), set(axs(i), 'Units', prevUnits{i}); end
    catch
        axMain = axs(end); % fallback
    end
end

%% ---------------- Explicit equations (for reference) ----------------
% tau_psi_segment  = taupsi_min / N;
% Vseg_mL          = Vpsi_mL / N;
% Kout_st          = 1 / taust_min;
% Kadv             = N / taupsi_min;
% Vmax_mM_per_min  = (199.8 * 60) * 0.00346;

%% ---------------- RHS function ----------------
function dydt = rhs_psindo_lac(t, y, p, idx)
    % Unpack
    Lst  = y(idx.Lst);       % mmol
    L    = y(idx.L);         % [N x 1] mmol
    GOS  = y(idx.GOS);       % [N x 1] mmol
    N    = p.N;

    % ---------- STOMACH ----------
    % No enzyme conversion in stomach; only flow/absorption + feed:
    dLst = p.Iin_st_func(t) ...
         - p.Kout_st * Lst ...
         - p.Kabs_st * Lst;

    % ---------- PSI: TRANSPORT ----------
    dL  = zeros(N,1);
    dG  = zeros(N,1);

    % Lactose advection
    dL(1)     =  p.Kout_st*Lst - p.Kadv * L(1);
    dL(2:N)   =  p.Kadv * L(1:N-1) - p.Kadv * L(2:N);

    % GOS advection (no upstream GOS inflow for seg1)
    dG(1)     = -p.Kadv * GOS(1);
    dG(2:N)   =  p.Kadv * GOS(1:N-1) - p.Kadv * GOS(2:N);

    % ---------- PSI: ABSORPTION ----------
    dL = dL - p.Kabs_lac * L;   % lactose absorption (default 0)
    % dG = dG - p.Kabs_gos * GOS; % GOS absorption (default 0)

    % ---------- PSI: ENZYME (Lactose → GOS with fraction phi) ----------
    % Concentration of lactose in each segment [mmol/L == mM]
    Cl_mM = L / p.Vseg_L;

    % Michaelis–Menten processing rate on lactose [mmol/(L*min)]
    vL_mM_per_min = p.Vmax_mM_per_min .* (Cl_mM ./ (p.Km_mM + Cl_mM));

    % Convert to amounts [mmol/min] by multiplying by segment volume [L]
    vL_mmol_per_min = vL_mM_per_min * p.Vseg_L;

    % Lactose is consumed by enzyme
    dL = dL - vL_mmol_per_min;

    % A fraction phi of consumed lactose appears as GOS
    dG = dG + p.phi * vL_mmol_per_min;

    % ---------- Pack ----------
    dydt = zeros(1 + 2*N, 1);
    dydt(idx.Lst) = dLst;
    dydt(idx.L)   = dL;
    dydt(idx.GOS) = dG;
end
