% psindo_substratee_sim
% Stomach + Proximal Small Intestine (458 CSTR segments) glucose→NDO model
% States are amounts [mmol]. 

clear; clc;

%% - Parameters 
N              = 458;          % number of PSI segments
phi            = 0.30;         % TG/H ratio (fraction of glucose-processing that makes NDO)

% Time 
tspan          = [0 600];      % min

% Stomach (C1: peripheral)
Gst0_mmol      = 50;           % bolus amount at t=0 (mmol)
Vst_mL         = 1500;         % mL
taust_min      = 90;           % min
Kout_st        = 1/taust_min;  % min^-1      (= 0.011111...)
Kabs_st        = 0;            % min^-1 (no stomach absorption)
Iin_st_func    = @(t) 0;       % mmol/min (no ongoing feed after bolus)

% PSI (C2: main) volumes & flow
Vpsi_mL        = 342;                  % total PSI working volume (mL)
Vseg_mL        = Vpsi_mL / N;          % per-segment volume (mL) ~ 0.7467 mL
taupsi_min     = 180;                  % total PSI transit time (min)
Kadv           = N / taupsi_min;       % min^-1 (segmental advective rate = K_in) ≈ 2.5444

% PSI absorption
Kabs_glu       = 0.071 ;        % min^-1 (glucose absorption from mixed meal)
Kabs_ndo       = 0.0;          % min^-1 (no NDO absorption)

% PSI brush-border enzyme kinetics (Michaelis–Menten on glucose)
kcat_s         = 93;                         % s^-1
kcat_min       = kcat_s * 60;                % min^-1
E_tot_mM       = 0.00346;                    % mmol/L (== mM)
Km_mM          = 6.7;                        % mmol/L (mM)
Vmax_mM_per_min= kcat_min * E_tot_mM;        % mmol/(L*min)  ≈ 19.3068

% Stomach enzyme terms are zero by spec (no conversion in stomach):
E_tot_st_mM    = 0;
Km_st_mM       = 0; 
kcat_st_min    = 0; 
Vmax_st        = 0; %

%%  Index map
% y = [ Gst ,  G(1..N) ,  NDO(1..N) ]     (all in mmol)
idx.Gst  = 1;
idx.G    = 2:(1+N);
idx.NDO  = (2+N):(1+2*N);

% Initial conditions
y0               = zeros(1 + 2*N,1);
y0(idx.Gst)      = Gst0_mmol;  % stomach bolus
% PSI glucose & NDO start at 0 mmol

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
p.Kabs_glu        = Kabs_glu;
p.Kabs_ndo        = Kabs_ndo;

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
[t,y] = ode15s(@(t,y) rhs_psindo(t,y,p,idx), tspan, y0, opts);

Gst  = y(:, idx.Gst);
Gpsi = y(:, idx.G);
NDO  = y(:, idx.NDO);

% Aggregates for quick viewing
Gpsi_tot = sum(Gpsi, 2);     % mmol
NDO_tot  = sum(NDO,  2);     % mmol

%% ---------------- Plots ----------------
figure; 
plot(t, Gst, 'LineWidth',1.5);
xlabel('Time (min)'); ylabel('G_{st} (mmol)');
title('Stomach glucose amount');

figure;
plot(t, Gpsi_tot, 'LineWidth',1.5);
xlabel('Time (min)'); ylabel('\Sigma G_{PSI} (mmol)');
title('Total PSI glucose');

figure;
plot(t, NDO_tot, 'LineWidth',1.5);
xlabel('Time (min)'); ylabel('\Sigma NDO_{PSI} (mmol)');
title('Total PSI NDO');

% Representative segment profiles
pick = [1, 25, 150, 300, 458];
figure; 
plot(t, Gpsi(:,pick), 'LineWidth',1.25);
xlabel('Time (min)'); ylabel('G_{seg} (mmol)');
title('Glucose in selected PSI segments');
legend("1","25","150","300","458",'Location','best');

figure; 
plot(t, NDO(:,pick), 'LineWidth',1.25);
xlabel('Time (min)'); ylabel('NDO_{seg} (mmol)');
title('NDO in selected PSI segments');
legend("1","25","150","300","458",'Location','best');
%% ===== One-page poster PDF with last five figures (axes labels + titles preserved) =====
outDir = fullfile(pwd, 'Poster_Figures');
if ~exist(outDir, 'dir'); mkdir(outDir); end

% Identify script name for filename (fallback if run from Command Window)
try
    baseName = mfilename; if isempty(baseName), baseName = 'session'; end
catch
    baseName = 'session';
end

% 1) Collect open, visible figures in numeric order
figs = findall(0,'Type','figure','Visible','on');
if isempty(figs)
    error('No open figures found. Run this AFTER you create your plots.');
end
[~,ord] = sort([figs.Number]); figs = figs(ord);
figs = figs(max(1,numel(figs)-4):numel(figs));   % keep last up to 5

% 2) Create one-page layout (Letter landscape; change to A4 if you like)
pageSizeInches = [11 8.5];  % [width height]
F = figure('Color','w','Units','inches','Position',[0 0 pageSizeInches]);
tlo = tiledlayout(F,2,3,'TileSpacing','compact','Padding','compact');
title(tlo, sprintf('%s — Poster Figures (one page)', baseName), ...
      'FontWeight','bold','FontSize',12);

% 3) Copy entire axes to preserve axis labels + plot titles
for k = 1:numel(figs)
    % Pick a source axes (prefer non-legend/non-colorbar, take the largest)
    axList = findobj(figs(k),'Type','axes','-not','Tag','legend','-not','Tag','Colorbar');
    if isempty(axList), axList = findobj(figs(k),'Type','axes'); end
    if isempty(axList)
        axBlank = nexttile(tlo); axis(axBlank,'off'); title(axBlank,'(no axes found)');
        continue;
    end
    % Choose the "main" axes by largest on-screen area
    try
        set(axList,'Units','pixels');
        pos = cell2mat(get(axList,'Position'));
        [~,imax] = max(pos(:,3).*pos(:,4));
        axSrc = axList(imax);
        set(axList,'Units','normalized');
    catch
        axSrc = axList(end);
    end

    % Reserve a tile, delete placeholder, then drop in a full copied axes
    axPlace = nexttile(tlo, k); delete(axPlace);
    axNew = copyobj(axSrc, F);      % copy ENTIRE axes (preserves XLabel/YLabel/Title/ticks)
    axNew.Parent = tlo;             % parent into the tiledlayout
    axNew.Layout.Tile = k;          % attach to this tile

    % Optional poster styling
    set(axNew,'FontSize',12,'LineWidth',1.25);

    % Try to recreate a legend if present in the source figure
    try
        lg = findobj(figs(k),'Type','legend');
        if ~isempty(lg)
            ch = findobj(axNew,'-property','DisplayName');
            names = string(get(ch,'DisplayName')); names = names(names~="");
            if ~isempty(names)
                legend(axNew, names, 'Location','best','Box','off');
            else
                legend(axNew, 'show','Location','best','Box','off');
            end
        end
    end
end

% Fill any remaining tiles (2x3 grid => 6 tiles total)
for r = (numel(figs)+1):6
    ax = nexttile(tlo, r); axis(ax,'off');
end

% 4) Render + export single-page vector PDF
drawnow;
outPDF = fullfile(outDir, sprintf('%s_onepage_poster.pdf', baseName));
exportgraphics(F, outPDF, 'ContentType','vector', 'Resolution',300);
fprintf('Saved one-page poster PDF (axes titles + plot titles preserved): %s\n', outPDF);
%% =====================================================================


%% ---------------- Explicit equations (for reference) ----------------
% tau_psi_segment  = taupsi_min / N;
% Vseg_mL          = Vpsi_mL / N;
% Kout_st          = 1 / taust_min;
% Kadv             = N / taupsi_min;
% Vmax_mM_per_min  = (93 * 60) * 0.00346;  % ≈ 19.3068

%% ---------------- RHS function ----------------
function dydt = rhs_psindo(t, y, p, idx)
    % Unpack
    Gst  = y(idx.Gst);       % mmol
    G    = y(idx.G);         % [N x 1] mmol
    NDO  = y(idx.NDO);       % [N x 1] mmol
    N    = p.N;

    % ---------- STOMACH ----------
    % Enzymes in stomach are zero by spec, so only flow/absorption + feed:
    dGst = p.Iin_st_func(t) ...
         - p.Kout_st * Gst ...
         - p.Kabs_st * Gst;
    % (If stomach MM ever needed:
    % Cst_mM = (Gst / p.Vst_L);
    % vst    = p.Vmax_st_mM_per_min * Cst_mM/(p.Km_st_mM + Cst_mM);
    % dGst   = dGst + (vst_form - vst_disp) * p.Vst_L; )

    % ---------- PSI: TRANSPORT ----------
    dG  = zeros(N,1);
    dN  = zeros(N,1);

    % Glucose advection
    dG(1)     =  p.Kout_st*Gst - p.Kadv * G(1);
    dG(2:N)   =  p.Kadv * G(1:N-1) - p.Kadv * G(2:N);

    % NDO advection (no upstream NDO inflow for seg1)
    dN(1)     = -p.Kadv * NDO(1);
    dN(2:N)   =  p.Kadv * NDO(1:N-1) - p.Kadv * NDO(2:N);

    % ---------- PSI: ABSORPTION ----------
    dG = dG - p.Kabs_glu * G;     % glucose absorption to blood
    % dN = dN - p.Kabs_ndo * NDO; % zero by spec (Kabs_ndo = 0)

    % ---------- PSI: ENZYME (Glucose → NDO source with fraction phi) ----------
    % Concentration of glucose in each segment [mmol/L == mM]
    Cg_mM = G / p.Vseg_L;

    % Michaelis–Menten processing rate on glucose [mmol/(L*min)]
    vG_mM_per_min = p.Vmax_mM_per_min .* (Cg_mM ./ (p.Km_mM + Cg_mM));

    % Convert to amounts [mmol/min] by multiplying by segment volume [L]
    vG_mmol_per_min = vG_mM_per_min * p.Vseg_L;

    % Glucose is consumed by enzyme
    dG = dG - vG_mmol_per_min;

    % A fraction phi of consumed glucose appears as NDO
    dN = dN + p.phi * vG_mmol_per_min;

    % ---------- Pack ----------
    dydt = zeros(1 + 2*N, 1);
    dydt(idx.Gst) = dGst;
    dydt(idx.G)   = dG;
    dydt(idx.NDO) = dN;
end
