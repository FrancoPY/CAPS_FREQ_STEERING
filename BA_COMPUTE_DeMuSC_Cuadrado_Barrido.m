probe = 'L14-5u';
basedir = fullfile(pwd,'CAPS-FRECUENCIA-STEERING');
angNum = -15:2.5:15;
nFrames = 1;
c0 = 1500;
B_r = 4;

mu = 10^-0.5;
tau = 0.1;
param.gridSize = 0.3e-3;
param.zMin = 10e-3;
param.zMax = 50e-3;
param.mu = mu;
param.tau = tau;
zMaxProc = 55e-3;

iters = [1 2 3 4 5 7 9 10 11 13 15 17 19 20 22 24 25 27 30 50 100 200];
maxIterTV = 7;

zc = 22.5; xc = 0; R = 7.5; L = 8; gap = 3;
xi  = [xc-L/2, xc+L/2];
zi  = [zc-L/2, zc+L/2];
xbL = [xc-R-gap-L/2, xc-R-gap];
xbR = [xc+R+gap, xc+R+gap+L/2];
zb  = zi;

logFile = fullfile(pwd,'resultados_cuadrado_barrido.txt');
fid = fopen(logFile,'w','n','UTF-8');
resultados = {};

sets(1).ref = 'Simulation_Bgnd_CAPS_FreqSteering_v7.1_m2';
sets(1).sam = 'Simulation_Inc_CAPS_FreqSteering_v7.1_m2';
sets(1).freqs = [3.5e6 4.5e6 5.5e6];
sets(2).ref = 'Simulation_Bgnd_CAPS_FreqSteering_v7_m2';
sets(2).sam = 'Simulation_Inc_CAPS_FreqSteering_v7_m2';
sets(2).freqs = [4e6 5e6 6e6];

for s = 1:numel(sets)
    refSample = sets(s).ref;
    samSample = sets(s).sam;
    freq_vect = sets(s).freqs;

    baAll = cell(1,numel(freq_vect));
    for f = 1:numel(freq_vect)
        [baAll{f}, x, z] = calcBaStack(freq_vect(f), refSample, samSample, probe, basedir, angNum, nFrames, c0, B_r, zMaxProc);
    end

    nCfg = numel(freq_vect) + 1;
    for c = 1:nCfg
        if c <= numel(freq_vect)
            baStack = baAll{c};
            nombre = sprintf('%.1f MHz', freq_vect(c)/1e6);
        else
            baStack = mean(cat(4, baAll{:}), 4);
            nombre = strjoin(arrayfun(@(q) sprintf('%.1f', q/1e6), freq_vect, 'UniformOutput', false), '+');
            nombre = [nombre ' MHz (conjunto)'];
        end

        param.maxIter = maxIterTV;
        prob = prepDeMuSc(baStack, x, z, angNum, param);
        res = invertDeMuSc(prob, param);

        X = prob.x(:).'*1000;
        Z = prob.z(:)*1000;
        [XX, ZZ] = meshgrid(X, Z);
        maskInc = XX>=xi(1) & XX<=xi(2) & ZZ>=zi(1) & ZZ<=zi(2);
        maskBg  = ((XX>=xbL(1) & XX<=xbL(2)) | (XX>=xbR(1) & XX<=xbR(2))) & ZZ>=zb(1) & ZZ<=zb(2);

        dualPrintf(fid, '\n===== %s | %s =====\n', nombre, refSample);
        dualPrintf(fid, 'Inc: n=%d | Fondo: n=%d\n', nnz(maskInc), nnz(maskBg));
        dualPrintf(fid, 'Iter\tInclusion\tFondo\n');

        AtA = prob.A'*prob.A;
        Aty = prob.A'*prob.y;
        for k = 1:numel(iters)
            raw = cgs(AtA, Aty, 1e-5, iters(k), [], [], 6*ones(size(prob.A,2),1));
            img = reshape(raw, prob.size);
            resultados(end+1,:) = imprimirStats(fid, nombre, sprintf('%d', iters(k)), img, maskInc, maskBg);
        end
        resultados(end+1,:) = imprimirStats(fid, nombre, sprintf('TV (iter %d)', maxIterTV), res.image, maskInc, maskBg);
        save(fullfile(pwd,'resultados_cuadrado_barrido.mat'), 'resultados');
    end
end
fclose(fid);

function fila = imprimirStats(fid, nombre, etiqueta, img, maskInc, maskBg)
    vInc = img(maskInc); vInc = vInc(~isnan(vInc));
    vBg  = img(maskBg);  vBg  = vBg(~isnan(vBg));
    fila = {nombre, etiqueta, mean(vInc), std(vInc), mean(vBg), std(vBg)};
    dualPrintf(fid, '%s\t%.2f ± %.2f\t%.2f ± %.2f\n', etiqueta, fila{3}, fila{4}, fila{5}, fila{6});
end

function dualPrintf(fid, fmt, varargin)
    fprintf(1, fmt, varargin{:});
    fprintf(fid, fmt, varargin{:});
end

function [baStack, x, z] = calcBaStack(freq, refSample, samSample, probe, basedir, angNum, nFrames, c0, B_r, zMaxProc)
    alpha = 0.10*((freq/1e6)^2)*100/8.686;
    alpha_r = alpha;
    freqStr = sprintf('%dMHz', round(freq/1e6));
    baStack = [];
    for a = 1:numel(angNum)
        angleStr = sprintf('Angle_%d', angNum(a));
        refDir = fullfile(basedir, refSample, probe, freqStr, 'bf', angleStr);
        samDir = fullfile(basedir, samSample, probe, freqStr, 'bf', angleStr);

        ref_L0 = load(fullfile(refDir, sprintf('%s_f1_LP.mat', refSample)));
        fs = ref_L0.fs;
        N = min(round(2*zMaxProc*fs/c0), size(ref_L0.rfLp,1));
        x = ref_L0.xAxis;

        bw = 0.8e6;
        Wn = [freq-bw/2 freq+bw/2] / (fs/2);
        hFilter = fir1(200, Wn);

        z = (1:N)' * (c0/fs) / 2;
        term = ((1-exp(-2*alpha_r*z))./(1-exp(-2*alpha*z)))*(alpha/alpha_r);

        P_ref_L = 0; P_ref_H = 0; P_sam_L = 0; P_sam_H = 0;
        for i = 1:nFrames
            rL = load(fullfile(refDir, sprintf('%s_f%d_LP.mat', refSample, i)));
            rH = load(fullfile(refDir, sprintf('%s_f%d_HP.mat', refSample, i)));
            sL = load(fullfile(samDir, sprintf('%s_f%d_LP.mat', samSample, i)));
            sH = load(fullfile(samDir, sprintf('%s_f%d_HP.mat', samSample, i)));
            P_ref_L = P_ref_L + abs(hilbert(filtfilt(hFilter, 1, rL.rfLp(1:N,:))));
            P_ref_H = P_ref_H + abs(hilbert(filtfilt(hFilter, 1, rH.rfHp(1:N,:))));
            P_sam_L = P_sam_L + abs(hilbert(filtfilt(hFilter, 1, sL.rfLp(1:N,:))));
            P_sam_H = P_sam_H + abs(hilbert(filtfilt(hFilter, 1, sH.rfHp(1:N,:))));
        end
        P_ref_L = P_ref_L/nFrames; P_ref_H = P_ref_H/nFrames;
        P_sam_L = P_sam_L/nFrames; P_sam_H = P_sam_H/nFrames;

        ratio = ((P_sam_L - P_sam_H).*P_ref_L) ./ ((P_ref_L - P_ref_H).*P_sam_L);
        B = B_r * sqrt(abs(ratio)) .* term;
        B_A = 2*(B - 1);
        B_A(B_A < -3 | B_A > 25) = NaN;
        B_A = fillmissing(B_A, 'linear', 1);
        B_A = fillmissing(B_A, 'linear', 2);

        lambda = c0/freq;
        muestras_ventana = round((2*10*lambda*fs)/c0);
        B_final = movmean(movmean(B_A, muestras_ventana, 1), 4, 2);

        if isempty(baStack)
            baStack = zeros(size(B_final,1), size(B_final,2), numel(angNum));
        end
        baStack(:,:,a) = B_final;
    end
end