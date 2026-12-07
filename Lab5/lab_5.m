meow
clc; clear; close all;

rng(211);

numFFT = 512;                  % Размер БПФ
numGuards = 106;               % Защитные поднесущие
numSymbols = 100;              % Количество символов
bitsPerSubCarrier = 2;         % 4-QAM
K_list = [2 3 4];              % Коэффициенты перекрытия
SNR_dB = 0:2:20;               % Диапазон SNR
L = numFFT - 2*numGuards;      % Количество активных поднесущих

figure(1);
hold on;
grid on;

figure(2);
hold on;
grid on;

nfftFilter = 16384;
dt = 0.01;
t = -2:dt:2;

for kIdx = 1:length(K_list)

    K = K_list(kIdx);

    % Коэффициенты PHYDYAS
    switch K

        case 2
            P = sqrt(2)/2;

        case 3
            P = [0.911438 0.411438];

        case 4
            P = [0.971960 sqrt(2)/2 0.235147];

    end

    % Импульсная характеристика
    g = ones(size(t));

    for i = 1:length(P)
        g = g + 2*P(i)*cos(2*pi*i*t/K);
    end

    % Интервал существования импульса
    idx = abs(t) <= K/2;

    figure(1);
    plot(t(idx)/(K/2),g(idx),'LineWidth',1.5,'DisplayName',['K = ' num2str(K)]);

    % Частотная характеристика
    G = fftshift(fft(g(idx),nfftFilter));
    fFilter = (-nfftFilter/2:nfftFilter/2-1) / (nfftFilter*dt);
    G_dB = 20*log10(abs(G)/max(abs(G)) + eps);

    figure(2);
    plot(fFilter,G_dB,'LineWidth',1.5,'DisplayName',['K = ' num2str(K)]);

end

figure(1);
xlabel('t / T');
ylabel('g(t)');
title('Импульсная характеристика PHYDYAS');
legend('show');
xlim([-1 1]);

figure(2);
xlabel('f/Fs');
ylabel('|G(f)|, дБ');
title('Частотная характеристика PHYDYAS');
legend('show');
xlim([-2 2]);
ylim([-100 5]);

%% 3. Формирование OFDM и расчёт спектра

sumOFDMSpec = zeros(numFFT,1);

for symIdx = 1:numSymbols

    inpDataOFDM = randi([0 1], bitsPerSubCarrier*L,1);  % Генерация информационных битов
    modData = qammod(inpDataOFDM,2^bitsPerSubCarrier,'InputType','bit','UnitAveragePower',true); % QAM-модуляция
    symOFDM = [zeros(numGuards,1); modData; zeros(numGuards,1)]; % Добавление защитных поднесущих

    % OFDM-модуляция
    txOFDM = sqrt(numFFT)*ifft(ifftshift(symOFDM));
    [P_OFDM,f] = pwelch(txOFDM,[],[],numFFT,1,'centered');

    sumOFDMSpec = sumOFDMSpec + P_OFDM;

end

% Усреднение спектра OFDM
sumOFDMSpec = sumOFDMSpec/numSymbols;
activeBand = abs(f) <= L/(2*numFFT); % Нормировка спектра
sumOFDMSpec = sumOFDMSpec / mean(sumOFDMSpec(activeBand));

% FBMC-OQAM: формирование и приём сигнала
sumFBMCSpecAll = zeros(numFFT,length(K_list));
BER_all = zeros(length(K_list),length(SNR_dB));
numBits = bitsPerSubCarrier*L/2;

for kIdx = 1:length(K_list)

    K = K_list(kIdx);

    %% Фильтр PHYDYAS

    switch K

        case 2
            HkOneSided = sqrt(2)/2;

        case 3
            HkOneSided = [0.911438 0.411438];

        case 4
            HkOneSided = [0.971960 sqrt(2)/2 0.235147];

    end

    % Симметричный фильтр
    Hk = [fliplr(HkOneSided) 1 HkOneSided];

    KF = K*numFFT;
    KL = K*L;

    dataSubCar = zeros(L,1);
    dataSubCarUp = zeros(KL,1);

    inpData = zeros(numBits,numSymbols);
    rxBits = zeros(numBits,numSymbols);

    txSigAll = complex(zeros(KF,numSymbols));
    symBuf = complex(zeros(2*KF,1));
    sumFBMCSpec = zeros(numFFT,1);

    %%  Передатчик FBMC-OQAM

    for symIdx = 1:numSymbols

        % Генерация информационных битов
        inpData(:,symIdx) = randi([0 1],numBits,1);
        % QAM-модуляция
        modData = qammod(inpData(:,symIdx), 2^bitsPerSubCarrier,'InputType','bit', 'UnitAveragePower',true);

        % OQAM: чередование действительной и мнимой частей
        if rem(symIdx,2) == 1

            dataSubCar(1:2:L) = real(modData);
            dataSubCar(2:2:L) = 1i*imag(modData);

        else

            dataSubCar(1:2:L) = 1i*imag(modData);
            dataSubCar(2:2:L) = real(modData);

        end

        % Передискретизация
        dataSubCarUp(:) = 0;
        dataSubCarUp(1:K:end) = dataSubCar;

        dataBitsUpPad = [zeros(numGuards*K,1); dataSubCarUp; zeros(numGuards*K,1)]; % Добавление защитных поднесущих
        X1 = filter(Hk,1,dataBitsUpPad);% Фильтрация PHYDYAS
        X = [X1(K:end); zeros(K-1,1)]; % Компенсация задержки фильтра
        txSymb = ifft(ifftshift(X)); % Обратное БПФ

        % Наложение соседних FBMC-символов
        symBuf = [symBuf(numFFT/2+1:end); complex(zeros(numFFT/2,1))];

        symBuf(KF+(1:KF)) = symBuf(KF+(1:KF)) + txSymb;

        % Текущий передаваемый сигнал
        currSym = complex(symBuf(1:KF));
        [P_FBMC,f] = pwelch(currSym,[],[],numFFT,1,'centered');
        sumFBMCSpec = sumFBMCSpec + P_FBMC;

        txSigAll(:,symIdx) = currSym;

    end

    % Усреднение спектра FBMC
    sumFBMCSpec = sumFBMCSpec/numSymbols;

    % Нормировка спектра
    sumFBMCSpec = sumFBMCSpec / mean(sumFBMCSpec(activeBand));
    sumFBMCSpecAll(:,kIdx) = sumFBMCSpec;

    %% Приём FBMC-OQAM в канале с АБГШ
    for snrIdx = 1:length(SNR_dB)

        snrdB = SNR_dB(snrIdx);

        for symIdx = 1:numSymbols

            % Переданный сигнал
            rxSig = txSigAll(:,symIdx);

            % Добавление АБГШ
            signalPower = mean(abs(rxSig).^2);% Средняя мощность сигнала
            snrLinear = 10^(snrdB/10); % в линейном масштабе
            noisePower = signalPower/snrLinear; % Мощность шума
            noise = sqrt(noisePower/2) * (randn(size(rxSig)) + 1i*randn(size(rxSig)));
            rxNsig = rxSig + noise;

            % Демодулятор FBMC-OQAM
            rxf = fftshift(fft(rxNsig));  % БПФ
            rxfmf = filter(Hk,1,rxf); % Согласованная фильтрация
            rxfmf = [rxfmf(K:end); zeros(K-1,1)];  % Компенсация задержки
            rxfmfg = rxfmf(numGuards*K+1:end-numGuards*K); % Удаление защитных поднесущих

            % OQAM: обработка действительной и мнимой частей
            if rem(symIdx,2)

                r1 = real(rxfmfg(1:2*K:end));
                r2 = imag(rxfmfg(K+1:2*K:end));
                rcomb = complex(r1,r2);

            else

                r1 = imag(rxfmfg(1:2*K:end));
                r2 = real(rxfmfg(K+1:2*K:end));
                rcomb = complex(r2,r1);

            end

            rcomb = (1/K)*rcomb; % Нормировка

            % QAM-демодуляция
            rxBits(:,symIdx) = qamdemod(rcomb, 2^bitsPerSubCarrier, 'OutputType','bit','UnitAveragePower',true);

        end

        % Расчёт BER
        BER = comm.ErrorRate;
        BER.ReceiveDelay = bitsPerSubCarrier*KL;
        berResult = BER(inpData(:),rxBits(:));
        BER_all(kIdx,snrIdx) = berResult(1);

    end

end

% спектры OFDM и FBMC-OQAM

figure;
hold on;
grid on;

plot(f,10*log10(sumOFDMSpec + eps),'k--','LineWidth',1.7,'DisplayName','OFDM');

for kIdx = 1:length(K_list)

    plot(f,10*log10(sumFBMCSpecAll(:,kIdx) + eps),  'LineWidth',1.5,'DisplayName',['FBMC-OQAM, K = ' num2str(K_list(kIdx))]);

end

xlabel('Нормированная частота');
ylabel('PSD, дБ');

title('Сравнение спектральных характеристик OFDM и FBMC-OQAM');

legend('show');
xlim([-0.5 0.5]);
ylim([-120 10]);

% BER
figure;
hold on;
grid on;

for kIdx = 1:length(K_list)

    berPlot = BER_all(kIdx,:);
    berPlot(berPlot == 0) = 0.5/(numBits*numSymbols);
    plot(SNR_dB, berPlot, 'o-','LineWidth', 1.5,'MarkerSize', 6, 'DisplayName', ['K = ' num2str(K_list(kIdx))]);

end

set(gca, 'YScale', 'log');
set(gca, 'YMinorGrid', 'on');

xlabel('SNR, дБ');
ylabel('BER');

title('Помехоустойчивость FBMC-OQAM в канале АБГШ');

legend('show');
ylim([1e-5 1]);
xlim([min(SNR_dB) max(SNR_dB)]);
