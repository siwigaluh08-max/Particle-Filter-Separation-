clear;
clc;

%% Parameter 
N = 50;
L = 100;
DT = 0.1;
MAX_SPEED = 2; 
BONDING_RADIUS = 10;
SEPARATION_RADIUS = 3; 
t_now = 0;
W_COHESION = 0.2;
W_SEPARATION = 0.5;    

%% Initialization
P = (2 * L) * rand(N, 2) - L;
V = 2 * rand(N, 2) - 1;
speeds_mag = sqrt(sum(V.^2));
V_unit = V ./ speeds_mag;
V = V_unit.*min(speeds_mag, MAX_SPEED);

%% Plot
figure;
h = plot(P(:, 1), P(:, 2), 'o', 'MarkerSize', 5, 'MarkerFaceColor', [0.2 0.8 1], 'MarkerEdgeColor', [0 0.5 1]); %Gambar partikel (titik)
hold on; 
h_lines = plot(NaN, NaN, 'w-', 'LineWidth', 1); hold off; %Garis antar partikel
set(gca, 'FontSize', 14);
set(gca, 'LineWidth', 2);
set(gca, 'Color',[0,0,0]);
set(gcf, 'Renderer' , 'painters');
box on;
axis equal;
judul = sprintf("Particles sim t = %d s", t_now);
title(judul);

%% Integral
while true
    V_new = zeros(N, 2); 
    t_now = t_now + DT;
    
    X_lines = [];
    Y_lines = [];
    
    for i = 1:N
        R = P - P(i, :);
        R_wrapped = R;
        R_wrapped(R > L) = R(R > L) - 2 * L;
        R_wrapped(R < -L) = R(R < -L) + 2 * L;
        distances = sqrt(sum(R_wrapped.^2, 2));
        
        % Identify neighbors
        neighbors_idx = find(distances > 0 & distances < BONDING_RADIUS);
        
        for k = 1:length(neighbors_idx)
            j = neighbors_idx(k); 
            
            % Hanya proses jika i < j (ini mencegah garis digambar dua kali)
            if i < j 
                real_dist = norm(P(i,:) - P(j,:)); % Cek jarak sebenarnya mencegah garis yang tidak diinginkan muncul pada layar
                
                if real_dist < BONDING_RADIUS
                    X_lines = [X_lines, P(i, 1), P(j, 1), NaN]; % Tambahkan data garis: [X_i, X_j, NaN]
                    Y_lines = [Y_lines, P(i, 2), P(j, 2), NaN]; % Tambahkan data garis: [Y_i, Y_j, NaN]
                end
            end
        end
     
        if isempty(neighbors_idx)
            V_new(i, :) = V(i, :); 
            continue;
        end
        
        % Initializatiton Vectors Rules
        V_coh = zeros(1, 2);
        V_sep = zeros(1, 2); 

        % Rules 1: Cohesion (Menuju pusat kawanan)
        num_neighbors = length(neighbors_idx);
        P_neighbors = R_wrapped(neighbors_idx, :);
        center_of_mass = sum(P_neighbors, 1) / num_neighbors;
        V_coh = (center_of_mass) * W_COHESION;

        % Rules 2: Separation (Menghindari yang terlalu dekat) ---
        dist_neighbors = distances(neighbors_idx); 
        close_neighbors_mask = dist_neighbors < SEPARATION_RADIUS;
        
        if any(close_neighbors_mask) 
            P_close_neighbors = P_neighbors(close_neighbors_mask, :);
            V_sep = -sum(P_close_neighbors, 1) * W_SEPARATION;
        end

        % Total Velocity Update
        V_total = V_coh + V_sep; 
        V_temp = V(i, :) + V_total;
        
        % Enforce
        speed = norm(V_temp);
        if speed > MAX_SPEED;
            V_temp = V_temp * (MAX_SPEED / speed);
        end
        
        V_new(i, :) = V_temp;
    end
    
    % Update all velocity and position
    V = V_new; 
    P = P + V * DT; 
    
    % Apply "wrapping" on position
    P(P > L) = P(P > L) - 2 * L;
    P(P < -L) = P(P < -L) + 2 * L;

    % Update plot
    set(h, 'XData', P(:, 1), 'YData', P(:, 2)); % Update partikel (titik)
    set(h_lines, 'XData', X_lines, 'YData', Y_lines);    
    judul = sprintf("Particles sim t = %.1f s", t_now);
    title(judul);
    drawnow;
end