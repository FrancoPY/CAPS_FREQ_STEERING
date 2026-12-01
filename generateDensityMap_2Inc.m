sample = 'Simulation_2Inc_CAPS_FreqSteering_v8';

Nx = 3000;
Ny = 2000;
dx = 0.02e-3;

sd_bg = 0.02;          % desviación estándar de fondo
scatterBoost = 3;      % factor multiplicador dentro de la inclusión
sd_inc = sd_bg * scatterBoost;

nFrames = 1;

% Geometría de la inclusión (debe coincidir con simulateInc9_2Inc_CAPS_steering_freq.m)
centerDepth = 22.5e-3;  % [m]
radius = [6.4e-3 5.1e-3];        % [m]
latOffset = 7e-3;
inclusion = makeDisc(Nx, Ny, round(centerDepth/dx), Ny/2 - round(latOffset/dx), round(radius(1)/dx)) | ...
            makeDisc(Nx, Ny, round(centerDepth/dx), Ny/2 + round(latOffset/dx), round(radius(2)/dx));

outputDir = fullfile(pwd, 'densityMaps', sample);
if ~exist(outputDir, 'dir'); mkdir(outputDir); end

% Frames
for ii = 1:nFrames

    outName = fullfile(outputDir, sprintf('frame%d', ii));
    if exist([outName '.mat'], 'file')
        fprintf('[frame %d] skipped\n', ii);
        continue
    end

    % Density de fondo
    rng('shuffle');

    density = 1000 * ones(Nx, Ny);
    density = density + 1000 * sd_bg * randn(size(density));

    % Refuerzo de dispersores dentro de la inclusión
    extraNoise = 1000 * sd_inc * randn(size(density));
    density(inclusion > 0) = 1000 + extraNoise(inclusion > 0);

    density = single(density);

    % Save
    save(outName, 'density', '-v7.3');
    fprintf('[frame %d] saved\n', ii);

end
