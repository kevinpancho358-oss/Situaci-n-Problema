% Parámetros
n = 0.85; % Eficiencia de captación (adimensional)
Ac_real = 200; % Área de captación real (m^2)
Ac = 2; % Área de captación equivalente del prototipo (m^2)
P_real = 0.004/86400; % Intensidad promedio de precipitación real (m/s)
alpha = sqrt(Ac_real/Ac); % Factor de escala

P = P_real/sqrt(alpha); % Intensidad equivalente de precipitación del prototipo (m/s)
Qe = n*Ac*P; % Caudal de entrada al prototipo (m^3/s)
k1 = 0.041; % Coeficiente hidráulico de transferencia (s^-1)
k2 = 0.0294; % Coeficiente equivalente de demanda (s^-1)

% Condiciones iniciales y parámetros
V10 = 0.001; % Volumen inicial del tanque 1 (m^3)
V20 = 0; % Volumen inicial del tanque 2 (m^3)
tf = 45; % Tiempo final de simulación (s)
h = 0.1; % Paso
t = 0:h:tf; % Tiempo de simulación
N = length(t); % Número de puntos temporales
V = zeros(2,N);
V(:,1) = [V10; V20]; % Condiciones iniciales

F = @(t,V) [Qe - k1*V(1); k1*V(1) - k2*V(2)]; % Definición del sistema de ecuaciones diferenciales

% Aplicación del método RK4
for i = 1:N-1 % Ciclo que recorre el intervalo temporal

    % Cálculo de las pendientes
    K1 = F(t(i), V(:,i));
    K2 = F(t(i)+h/2, V(:,i)+h*K1/2);
    K3 = F(t(i)+h/2, V(:,i)+h*K2/2);
    K4 = F(t(i)+h, V(:,i)+h*K3);

    V(:,i+1) = V(:,i) + h/6*(K1+2*K2+2*K3+K4); % Cálculo de V con promedio de las pendientes
end

V1 = V(1,:)*1000; % Extracción y conversión de los volúmenes del tanque 1 (L)
V2 = V(2,:)*1000; % Extracción y conversión de los volúmenes del tanque 2 (L)

% Gráficas de la solución numérica del prototipo
figure;
plot(t,V1);
hold on;
plot(t,V2);
title('Simulación del prototipo mediante RK4');
xlabel('Tiempo (s)');
ylabel('Volumen (L)');
legend('Tanque de captación','Tanque de almacenamiento');

% Escalamiento
t_real = sqrt(alpha)*t; % Escalamiento del tiempo de la simulación
V1_real = alpha^3*V1; % Escalamiento de V1 (L)
V2_real = alpha^3*V2; % Escalamiento de V2 (L)

% Gráficas de la solución numérica a escala real
figure;
plot(t_real,V1_real);
hold on;
plot(t_real,V2_real);
title('Simulación del sistema real mediante RK4');
xlabel('Tiempo (s)');
ylabel('Volumen (L)');
legend('Tanque de captación','Tanque de almacenamiento');

% Tablas de tiempos y volúmenes
tt = [0 1 2 3 5 10 15 25 30 35 40 45];
i = round(tt/h)+1;

tabla_V1 = table(t(i)', t_real(i)', V1(i)', V1_real(i)', 'VariableNames', {'Tiempo_prototipo_s','Tiempo_real_s','V1_prototipo_L','V1_real_L'});
tabla_V2 = table(t(i)', t_real(i)', V2(i)', V2_real(i)', 'VariableNames', {'Tiempo_prototipo_s','Tiempo_real_s','V2_prototipo_L','V2_real_L'});

disp('Tanque de captación');
disp(tabla_V1);

disp('Tanque de almacenamiento');
disp(tabla_V2);

% Datos experimentales
t_exp = 0:tf; % Tiempo experimental (s)

V1_exp = [1 0.96 0.92 0.90 0.87 0.83 0.80 0.77 0.74 0.71 0.68 0.65 0.62 0.59 0.56 0.53 0.50 0.47 0.44 0.41 0.38 0.35 0.32 0.29 0.26 0.23 0.20 0.17 0.15 0.12 0.10 0.08 0.05 0.03 0.02 0.01 0.01 0.01 0.01 0.01 0.01 0.01 0.01 0.01 0.01 0.01];
V2_exp = [0 0.04 0.08 0.11 0.14 0.17 0.19 0.21 0.23 0.25 0.26 0.27 0.28 0.29 0.29 0.30 0.30 0.30 0.30 0.30 0.30 0.30 0.30 0.30 0.30 0.29 0.29 0.29 0.28 0.28 0.28 0.27 0.27 0.26 0.25 0.24 0.23 0.22 0.21 0.20 0.19 0.18 0.17 0.16 0.15 0.14];

% Extracción de los resultados numéricos en los tiempos experimentales
indices_exp = round(t_exp/h)+1;
V1_sim = V1(indices_exp); % Volumen simulado del tanque 1 (L)
V2_sim = V2(indices_exp); % Volumen simulado del tanque 2 (L)
V1_sim_real = V1_real(indices_exp); % Volumen simulado del tanque 1 a escala real (L)
V2_sim_real = V2_real(indices_exp); % Volumen simulado del tanque 2 a escala real (L)

% Cálculo del error cuadrático medio (MSE)
MSE_V1 = mean((V1_exp-V1_sim).^2); % MSE del tanque 1 (L^2)
MSE_V2 = mean((V2_exp-V2_sim).^2); % MSE del tanque 2 (L^2)

% Tabla de errores
tabla_error = table([MSE_V1; MSE_V2], 'VariableNames', {'MSE_L2'}, 'RowNames', {'Captacion','Almacenamiento'});

disp('Error cuadrático medio');
disp(tabla_error);

% Gráfica comparativa del tanque de captación del prototipo
figure;
plot(t,V1);
hold on;
plot(t_exp,V1_exp);
title('Comparación del tanque de captación del prototipo');
xlabel('Tiempo (s)');
ylabel('Volumen (L)');
legend('Simulación RK4','Experimental');

% Gráfica comparativa del tanque de almacenamiento del prototipo
figure;
plot(t,V2);
hold on;
plot(t_exp,V2_exp);
title('Comparación del tanque de almacenamiento del prototipo');
xlabel('Tiempo (s)');
ylabel('Volumen (L)');
legend('Simulación RK4','Experimental');

% Escalamiento
t_exp_real = sqrt(alpha)*t_exp; % Escalamiento del tiempo experimental
V1_exp_real = alpha^3*V1_exp; % Escalamiento de V1 experimental (L)
V2_exp_real = alpha^3*V2_exp; % Escalamiento de V2 experimental (L)

% Tablas comparativas de tiempos y volúmenes
j = tt+1; % Selección de los tiempos de las tablas anteriores

tabla_comp_V1 = table(t_exp(j)', t_exp_real(j)', V1_exp(j)', V1_sim(j)', V1_exp_real(j)', V1_sim_real(j)', 'VariableNames', {'Tiempo_prototipo_s','Tiempo_real_s','Experimental_prototipo_L','Simulado_prototipo_L','Experimental_real_L','Simulado_real_L'});
tabla_comp_V2 = table(t_exp(j)', t_exp_real(j)', V2_exp(j)', V2_sim(j)', V2_exp_real(j)', V2_sim_real(j)', 'VariableNames', {'Tiempo_prototipo_s','Tiempo_real_s','Experimental_prototipo_L','Simulado_prototipo_L','Experimental_real_L','Simulado_real_L'});

disp('Comparación del tanque de captación');
disp(tabla_comp_V1);

disp('Comparación del tanque de almacenamiento');
disp(tabla_comp_V2);

% Gráfica comparativa del tanque de captación a escala real
figure;
plot(t_real,V1_real);
hold on;
plot(t_exp_real,V1_exp_real);
title('Comparación del tanque de captación a escala real');
xlabel('Tiempo (s)');
ylabel('Volumen (L)');
legend('Simulación RK4','Experimental escalado');

% Gráfica comparativa del tanque de almacenamiento a escala real
figure;
plot(t_real,V2_real);
hold on;
plot(t_exp_real,V2_exp_real);
title('Comparación del tanque de almacenamiento a escala real');
xlabel('Tiempo (s)');
ylabel('Volumen (L)');
legend('Simulación RK4','Experimental escalado');