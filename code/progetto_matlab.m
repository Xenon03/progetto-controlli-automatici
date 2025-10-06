close all; clear;

%% parametri
m = 1;
beta = 2;
k = 200;
V0 = 6e-4;
P0 = 101325;
Aa = 2e-4;
Ab = 1e-4;
Fs = 4;
Vs = 0.09;
FL = 100;
x1_e = 0.1;
x2_e = 0;
x_e = [x1_e;x2_e];
u_e = ( P0 * Ab * ((V0 + Aa * x1_e) / (V0 - Ab * x1_e)) + Fs + k * x1_e + FL ) / Aa;

%% progetto del regolatore statico RR_s
A=[0 1 ; (-P0)*Ab/m *((Aa*(V0-Ab*x1_e)+Ab*(V0 + Aa*x1_e))/(V0 -Ab*x1_e)^2)-(k/m) -beta/m+2*Fs*x2_e*exp(-(x2_e/Vs)^2)/(m*(Vs^2))] ;
B=[0 ; Aa/m];
C=[1 0];
D=0;
sys = ss(A, B, C, D);
G = tf(sys);
s = tf('s');
p = pole(G);

% specifiche
e_star = 0.04;
WW = 0.1;
DD = 0.1;
A_d = 40;
A_n = 90;
Mf_min = 50;    % margine di fase minimo da specifica

% errore a regime
mu_s_error = (DD+WW)/e_star;
mu_s_dist = 10^(A_d/20);
G_0 = evalfr(G, 0);

RR_s = max(mu_s_error / G_0, mu_s_dist / G_0) * 1.2;  % traslato in alto di poco per rispettare vincolo su attenuazione A_d
GG_e = RR_s * G;

% sovreaelongazione percentuale
S_star = 10;
epsilon_perc = 5;
xi_star = abs(log(S_star/100))/sqrt(pi^2 + log(S_star/100)^2);
xi_adjusted = xi_star + 0.005; % per rispettare vincolo su sovraelongazione
Mf_S_min = 100 * xi_adjusted;
Mf_star = max(Mf_min, Mf_S_min);

% tempo di assestamento
T_star = 8e-3;
omega_c_min = 300/(Mf_star*T_star);

infty = 1000; % costante utile per il plot

omega_d_min = 1e-5;
omega_d_max = 10;
omega_n_min = 1e5;
omega_n_max = 5e6;

omega_plot_min = omega_d_min;
omega_plot_max = omega_n_max;
omega_c_max = omega_n_min;

%% progetto regolatore dinamico RR_d (scenario B)

omega_c_star = 800;

mag_omega_c_star = abs(evalfr(GG_e,1i*omega_c_star));
arg_omega_c_star = rad2deg(angle(evalfr(GG_e,1i*omega_c_star)));

M_star = 1/mag_omega_c_star;
phi_star = Mf_star + 5 - 180 - arg_omega_c_star;

tau = (M_star - cos(phi_star*pi/180))/(omega_c_star*sin(phi_star*pi/180));
alpha_tau = (cos(phi_star*pi/180) - 1/M_star)/(omega_c_star*sin(phi_star*pi/180));
alpha = alpha_tau / tau;

high_freq_pole = 1 / (1 + s/1.3e4);
RR_d = (1 + tau*s) / (1 + alpha_tau*s) * high_freq_pole;

%% funzioni in anello chiuso
RR = RR_s * RR_d;   % regolatore
LL = RR * G;        % funzione di anello
SS = 1 / (1 + LL);  % funzione di sensitività
FF = LL / (1 + LL); % funzione di sensitività complementare


%% PLOT 1: diagramma di Bode
f1 = figure(1);
ds = 200;   % quanto allargare le figure
f1.Position(1:2) = f1.Position(1:2) - ds;
f1.Position(3:4) = f1.Position(3:4) + ds;

hold on;

patch_ad = patch([omega_d_min, omega_d_min, omega_d_max, omega_d_max], [-infty, A_d, A_d, -infty], 'r', 'FaceAlpha', 0.2, 'EdgeAlpha', 0);
patch_an = patch([omega_n_min, omega_n_min, omega_n_max, omega_n_max], [infty, -A_n, -A_n, infty], 'g', 'FaceAlpha', 0.2, 'EdgeAlpha', 0);
patch_omega_c_min = patch([omega_d_min, omega_d_min, omega_c_min, omega_c_min], [-100, 0, 0, -100], 'b', 'FaceAlpha', 0.2, 'EdgeAlpha', 0);
bode(GG_e, {omega_plot_min, omega_plot_max});
bode(LL, {omega_plot_min, omega_plot_max});
legend([patch_ad, patch_an, patch_omega_c_min], 'A_d', 'A_n', '\omega_{c,min}', 'Location','southwest');


patch_mf = patch([omega_c_min, omega_c_min, omega_c_max, omega_c_max], [-infty, Mf_star - 180, Mf_star - 180, -infty], 'r', 'FaceAlpha', 0.2, 'EdgeAlpha', 0);
legend(patch_mf, 'Mf', 'Location','southwest');
grid on;

%% PLOT 2: verifica prestazioni in anello chiuso
f2 = figure(2);
f2.Position(1:2) = f2.Position(1:2) - ds;
f2.Position(3:4) = f2.Position(3:4) + ds;
T_simulation = T_star * 10;
step(WW*FF, T_simulation);
LV = real(evalfr(WW*FF,0));

% vincolo sovraelongazione
patch_S_star = patch([0, 0, T_simulation,T_simulation],[LV*(1+S_star/100),LV*2,LV*2,LV*(1+S_star/100)],'r','FaceAlpha',0.2,'EdgeAlpha',0.5);

% vincolo tempo di assestamento
patch_T_star = patch([T_star,T_star,T_simulation,T_simulation],[LV*(1+epsilon_perc/100),LV*2,LV*2,LV*(1+epsilon_perc/100)],'g','FaceAlpha',0.2,'EdgeAlpha',0.2);
patch([T_star,T_star,T_simulation,T_simulation],[LV*(1-epsilon_perc/100),-LV*2,-LV*2,LV*(1-epsilon_perc/100)],'g','FaceAlpha',0.2,'EdgeAlpha',0.2);
legend([patch_S_star, patch_T_star], 'Vincolo sovraelongazione %', 'Vincolo tempo di assestamento al 5%', 'Location','southeast');


%% PLOT 3: test attenuazione disturbo in uscita
f3 = figure(3);
f3.Position(1:2) = f3.Position(1:2) - ds;
f3.Position(3:4) = f3.Position(3:4) + ds;
hold on; grid on;
tt = 0:0.01:10;
dd = 0;
for k=1:4
    dd = dd + 0.02*sin(k*tt);
end
y_d = lsim(SS,dd,tt);
plot(tt, dd, 'b');
plot(tt, y_d, 'g');
plot(tt, dd / 100, 'r');
legend('d(t)', 'y_d(t)', '^{d(t)}/_{100}');

%% PLOT 4: test attenuazione disturbo di misura
f4 = figure(4);
f4.Position(1:2) = f4.Position(1:2) - ds;
f4.Position(3:4) = f4.Position(3:4) + ds;
hold on; grid on;
tt = 0:1e-8:7e-5;
nn = 0;
for k=1:4
    nn = nn + 0.05*sin(2e5*k*tt);
end
y_n = lsim(-FF,nn,tt);
plot(tt, nn, 'b');
plot(tt, y_n, 'g');
legend('n(t)', 'y_n(t)');

disp("Premere qualsiasi tasto per chiudere le immagini create e avviare l'animazione");
pause;
close all;
% Aspetta finché tutte le figure non sono chiuse
while ~isempty(findall(0, 'Type', 'Figure'))
    pause(0.1); % Attendi brevemente per ridurre il carico di CPU
end

%%%%%%%%%%%%%%%%%%%%%%PUNTO OPZIONALE%%%%%%%%%%%%%%%%%%%%%%%%

%% Aggiunta di parametri al sistema
m = 1;            % Massa del pistone (kg)
k = 500;          % Costante elastica della molla (N/m)
beta = 2;         % Coefficiente di smorzamento (Ns/m)
Aa = 2e-4;        % Area della camera A (m^2)
Ab = 1e-4;        % Area della camera B (m^2)
P_min = 550662.5; % Pressione minima (Pa)
P_max = 800000;   % Pressione massima (Pa)
f = 1/20;         % Frequenza della variazione (Hz) (Periodo = 20s)
P0 = P_min;       % Pressione di riferimento (Pa)
V0 = 6e-4;        % Volume iniziale (m^3)
Fs = 4;           % Forza di attrito statico (N)
vs = 0.09;        % Scala di velocità per attrito (m/s)
F_L = 100;        % Forza esterna (N)
z_max = 1;        % Limite massimo di spostamento (m)
L_stelo = 0.25;   % Lunghezza costante dello stelo (m)

%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Prima dei regolatori %%
%%%%%%%%%%%%%%%%%%%%%%%%%%
Pa = @(t) (P_max - P_min)/2 * (1 + sin(2*pi* f * t)) + P_min; % Pressione ciclica

%% Definizione e simulazione dell'ODE del sistema
odefun = @(t, x) [x(2); (Pa(t) * Aa - P0 * Ab * (V0+Ab*x(1))/(V0-Ab*x(1)) - beta * x(2) - k * x(1) - FL) / m];
tspan = 0:0.05:20;  % Simulazione di 20 secondi
x0 = [0.1; 0];      % Posizione e velocità iniziali
[t, X] = ode45(odefun, tspan, x0);
z = X(:,1);         % Spostamento
z(z > z_max) = z_max;  % Limita z a z_max
u = arrayfun(Pa, t); % Ingresso (pressione)

% Interpolazione dei dati prima dell'animazione
z_anim = interp1(t, z, tspan, 'linear');
u_anim = interp1(t, u, tspan, 'linear');

% Impostazione della figura
figanim1 = figure(1);
set(figanim1, 'Position', [100, 100, 700, 500]);

% Inizializzazione dei grafici
subplot(2,1,1);
yyaxis left;
p_press = plot(NaN, NaN, 'b', 'LineWidth', 1.5);
ylabel('Pressione [bar]');
ylim([P_min/1e5 - 0.1, P_max/1e5 + 0.1]);

yyaxis right;
p_disp = plot(NaN, NaN, 'r', 'LineWidth', 1.5);
ylabel('Spostamento [m]');
ylim([min(z_anim) - 0.01, max(z_anim) + 0.01]);

legend('Ingresso P_a [bar]', 'Uscita z [m]', 'Location', 'Best');
title('Evoluzione del sistema');
xlabel('Tempo [s]');
xlim([0 20]);
grid on;

% Precreazione della seconda subplot per il cilindro
subplot(2,1,2);
axis([-0.4 0.4 -0.1 0.1]);
hold on;
xlabel('Posizione (m)');
title('Animazione del cilindro e pistone');

% Struttura del cilindro (definita una sola volta)
plot([-0.3, -0.18], [-0.05, -0.05], 'k', 'LineWidth', 3);
line([-0.18, -0.18], [-0.06, -0.04], 'Color', 'k', 'LineWidth', 3);
line([-0.15, -0.15], [-0.06, -0.04], 'Color', 'k', 'LineWidth', 3);
plot([-0.15, 0.12], [-0.05, -0.05], 'k', 'LineWidth', 3);
line([0.12, 0.12], [-0.06, -0.04], 'Color', 'k', 'LineWidth', 3);
line([0.15, 0.15], [-0.06, -0.04], 'Color', 'k', 'LineWidth', 3);
plot([0.15, 0.2], [-0.05, -0.05], 'k', 'LineWidth', 3);
plot([-0.3, 0.2], [0.05, 0.05], 'k', 'LineWidth', 3);
line([0.2, 0.2], [-0.05, 0.05], 'Color', 'k', 'LineWidth', 3);
line([-0.3, -0.3], [-0.05, 0.05], 'Color', 'k', 'LineWidth', 3);

% Inizializzazione del pistone con una posizione valida (es. -0.1)
pistone_handle = rectangle('Position', [-0.1, -0.05, 0.02, 0.10], 'FaceColor', 'k');

% Inizializzazione dell'asta del pistone
asta_handle = plot(NaN, NaN, 'k', 'LineWidth', 5);

% Animazione
for i = 1:length(tspan)
    if ~isvalid(figanim1)
        break;
    end

    % Aggiorna i dati dei tracciati
    set(p_press, 'XData', tspan(1:i), 'YData', u_anim(1:i)/1e5);
    set(p_disp, 'XData', tspan(1:i), 'YData', z_anim(1:i));

    % Rimuovi il pistone e l'asta precedente (se esistenti)
    if i >= 1
        delete(pistone_handle); 
        delete(asta_handle); 
    end
    
    % Pistone e stelo
    pistone_x = z_anim(i);  % Posizione del pistone basata sull'uscita
    pistone_handle = rectangle('Position', [pistone_x, -0.05, 0.02, 0.10], 'FaceColor', 'k');
    asta_handle = plot([pistone_x + 0.02, pistone_x + 0.02 + L_stelo], [0, 0], 'k', 'LineWidth', 5);

    pause(0.1); % Impostare una pausa maggiore per migliorare la fluidità
    drawnow;
end

clf;

%%%%%%%%%%%%%%%%%%%%%%%
%% Dopo i regolatori %%
%%%%%%%%%%%%%%%%%%%%%%%

x0 = [0.5; 0];      % stato iniziale
f = 1/5;            % ridefinisco la frequenza in modo da avere un periodo più piccolo

uu = 0.1*square(2*pi*f*tspan, 50); % onda quadra in ingresso

[YY, TT, XX] = lsim(FF, uu, tspan, x0); % Simulazione con FF
% Impostazione della figura
figanim2 = figure(1);
set(figanim2, 'Position', [100, 100, 700, 500]);

subplot(2,1,1);
h1 = plot(NaN, NaN, 'b'); % Ingresso
hold on;
h2 = plot(NaN, NaN, 'r'); % Uscita
xlabel('Tempo [s]');
ylabel('Spostamento [m]');
legend('Ingresso [m]', 'Uscita [m]', 'Location', 'Best');
title('Evoluzione del sistema');
xlim([0, max(TT)]);
ylim([min(YY) - 0.1, max(YY) + 0.1]);
grid on;

% Precreazione della seconda subplot per il cilindro
subplot(2,1,2);
axis([-0.4 0.4 -0.1 0.1]);
hold on;
xlabel('Posizione (m)');
title('Animazione del cilindro e pistone');

% Struttura del cilindro 
plot([-0.3, -0.18], [-0.05, -0.05], 'k', 'LineWidth', 3);
line([-0.18, -0.18], [-0.06, -0.04], 'Color', 'k', 'LineWidth', 3);
line([-0.15, -0.15], [-0.06, -0.04], 'Color', 'k', 'LineWidth', 3);
plot([-0.15, 0.12], [-0.05, -0.05], 'k', 'LineWidth', 3);
line([0.12, 0.12], [-0.06, -0.04], 'Color', 'k', 'LineWidth', 3);
line([0.15, 0.15], [-0.06, -0.04], 'Color', 'k', 'LineWidth', 3);
plot([0.15, 0.2], [-0.05, -0.05], 'k', 'LineWidth', 3);
plot([-0.3, 0.2], [0.05, 0.05], 'k', 'LineWidth', 3);
line([0.2, 0.2], [-0.05, 0.05], 'Color', 'k', 'LineWidth', 3);
line([-0.3, -0.3], [-0.05, 0.05], 'Color', 'k', 'LineWidth', 3);

% Inizializzazione del pistone con una posizione valida 
pistone_handle = rectangle('Position', [-0.1, -0.05, 0.02, 0.10], 'FaceColor', 'k');

% Inizializzazione dell'asta del pistone
asta_handle = plot(NaN, NaN, 'k', 'LineWidth', 5);

% Animazione
for i = 1:length(TT)
    if ~isvalid(figanim2)
        break;
    end

    % Aggiorna i dati del grafico di spostamento
    set(h1, 'XData', TT(1:i), 'YData', uu(1:i)); % Aggiorna ingresso
    set(h2, 'XData', TT(1:i), 'YData', YY(1:i)); % Aggiorna uscita

    % Rimuovi il pistone e l'asta precedente (se esistenti)
    if i >= 1
        delete(pistone_handle);
        delete(asta_handle); 
    end
    
    % Pistone e stelo
    pistone_x = YY(i);  % Posizione del pistone basata sull'uscita
    pistone_handle = rectangle('Position', [pistone_x, -0.05, 0.02, 0.10], 'FaceColor', 'k');
    asta_handle = plot([pistone_x + 0.02, pistone_x + 0.02 + L_stelo], [0, 0], 'k', 'LineWidth', 5);

    pause(0.1); 
    drawnow;
end
