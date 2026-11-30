мяу мяу
clc; clear; close all;

N_fft = 2048;
NumSC = 1600;
M = 16;
N_symbols = 500;

N_slm = 8;
NumBlocks = 4;
ClipLevel = 2;
NumIterations = 3;

z = 0:1:12;
EbN0_dB = 0:2:20;

% Параметры 
NumSC_list = [256 512 800 1200 1600 1800];
ClipLevel_list = [1 1.5 2 2.5 3];
Iterations_list = [1 2 3 5 10];
Nslm_list = [1 2 4 8 16];
NumBlocks_list = [2 4 8];

% Источник и Mapper
data = randi([0 M-1], N_symbols, max(NumSC_list));
modData = qammod(data, M);

Es = mean(abs(qammod(0:M-1, M)).^2)/N_fft;

%% Выбор исследования
% 1 - количество поднесущих
% 2 - уровень клиппирования
% 3 - количество итераций
% 4 - количество последовательностей SLM
% 5 - количество блоков PTS

Research = 1;

switch Research
    case 1
        ParamList = NumSC_list;
        Algorithm = 1;
    case 2
        ParamList = ClipLevel_list;
        Algorithm = 2;
    case 3
        ParamList = Iterations_list;
        Algorithm = 2;
    case 4
        ParamList = Nslm_list;
        Algorithm = 3;
    case 5
        ParamList = NumBlocks_list;
        Algorithm = 4;
end

% Формирование OFDM и обработка
tx_results = cell(length(ParamList),1);
PAPR_results = zeros(length(ParamList),length(z));
PSD_results = zeros(length(ParamList),N_fft);

for m = 1:length(ParamList)

    % Частотная сетка
    if Research == 1
        NumSC_cur = ParamList(m);
    else
        NumSC_cur = NumSC;
    end

    guard = (N_fft-NumSC_cur)/2;
    active_idx = guard+1:N_fft-guard;

    % Формирование OFDM-сигнала
    X = zeros(N_symbols,N_fft);
    X(:,active_idx) = modData(:,1:NumSC_cur);

    tx_original = ifft(ifftshift(X,2),N_fft,2);

    % Выбор алгоритма
    switch Research
        case 1
            Param = 0;
            Iter = 1;
        case 2
            Param = ParamList(m);
            Iter = 1;
        case 3
            Param = ClipLevel;
            Iter = ParamList(m);
        case 4
            Param = ParamList(m);
            Iter = 1;
        case 5
            Param = ParamList(m);
            Iter = 1;
    end

    tx_reduced = reducePAPR(X,tx_original,active_idx,N_fft,guard,Algorithm,Param,Iter);

    tx_results{m} = tx_reduced;

    %% PAPR и CCDF
    PAPR = 10*log10(max(abs(tx_reduced).^2,[],2)./mean(abs(tx_reduced).^2,2));

    for k = 1:length(z)
        PAPR_results(m,k) = mean(PAPR > z(k));
    end

    %% PSD
    signal = reshape(tx_reduced.',1,[]);
    [P,f] = pwelch(signal,[],[],N_fft,1,'centered');

    PSD_results(m,:) = 10*log10(P);

end

% Исходный сигнал для сравнений
if Research ~= 1

    guard = (N_fft-NumSC)/2;
    active_idx = guard+1:N_fft-guard;

    X = zeros(N_symbols,N_fft);
    X(:,active_idx) = modData(:,1:NumSC);

    tx_original = ifft(ifftshift(X,2),N_fft,2);

    PAPR_original = 10*log10(max(abs(tx_original).^2,[],2)./ mean(abs(tx_original).^2,2));

    CCDF_original = zeros(size(z));

    for k = 1:length(z)
        CCDF_original(k) = mean(PAPR_original > z(k));
    end

    [P_original,f] = pwelch(reshape(tx_original.',1,[]),[],[],N_fft,1,'centered');

end

%% Графики CCDF
figure;
hold on;

if Research ~= 1
    semilogy(z,CCDF_original,'k','LineWidth',1.5);
end

for m = 1:length(ParamList)
    semilogy(z,PAPR_results(m,:),'LineWidth',1.5);
end

grid on;
xlabel('PAPR, dB');
ylabel('CCDF');

if Research == 1
    legend(string(ParamList),'Location','best');
else
    legend(['Исходный OFDM',string(ParamList)],'Location','best');
end

title('CCDF пик-фактора OFDM');

%% Графики PSD
if Research == 2 || Research == 3

    figure;
    hold on;

    plot(f,10*log10(P_original),'k','LineWidth',1.5);

    for m = 1:length(ParamList)
        plot(f,PSD_results(m,:),'LineWidth',1.5);
    end

    grid on;
    xlabel('Частота');
    ylabel('PSD, dB');
    legend(['Исходный OFDM',string(ParamList)],'Location','best');
    title('Спектральная плотность мощности');

end

%% BER
if Research == 2 || Research == 3

    BER = zeros(length(ParamList)+1,length(EbN0_dB));

    for n = 1:length(EbN0_dB)

        EbN0 = 10^(EbN0_dB(n)/10);
        noisePower_freq = mean(abs(qammod(0:M-1,M)).^2)/(log2(M)*EbN0);
        noisePower_time = noisePower_freq / N_fft;  
        noise = sqrt(noisePower_time/2)*(randn(size(tx_original))+1j*randn(size(tx_original)));

        % Исходный OFDM
        rx = tx_original + noise;
        Y = fftshift(fft(rx,N_fft,2),2);
        rxData = Y(:,active_idx);

        BER(1,n) = mean(qamdemod(rxData,M) ~= data(:,1:NumSC),'all');

        % OFDM после алгоритма
        for m = 1:length(ParamList)

            rx = tx_results{m} + noise;
            Y = fftshift(fft(rx,N_fft,2),2);
            rxData = Y(:,active_idx);

            BER(m+1,n) = mean(qamdemod(rxData,M) ~= data(:,1:NumSC),'all');

        end
    end

    figure;
    semilogy(EbN0_dB,BER(1,:),'k','LineWidth',1.5);
    hold on;

    for m = 1:length(ParamList)
        semilogy(EbN0_dB,BER(m+1,:),'LineWidth',1.5);
    end

    grid on;
    xlabel('E_b/N_0, dB');
    ylabel('BER');
    legend(['Исходный OFDM',string(ParamList)],'Location','best');
    title('Помехоустойчивость OFDM');

end

%% Функция снижения PAPR
function tx_out = reducePAPR(X,tx,active_idx,N_fft,guard,Algorithm,Param,Iterations)

tx_out = zeros(size(tx));

switch Algorithm

    case 1
        tx_out = tx;

    case 2
        tx_out = tx;

        for it = 1:Iterations
            for k = 1:size(tx,1)

                x = tx_out(k,:);
                A = Param*sqrt(mean(abs(x).^2));

                x(abs(x)>A) = A.*exp(1j*angle(x(abs(x)>A)));

                X_clip = fftshift(fft(x,N_fft));

                X_clip(1:guard) = 0;
                X_clip(N_fft-guard+1:end) = 0;

                tx_out(k,:) = ifft(ifftshift(X_clip),N_fft);

            end
        end

    case 3
        for k = 1:size(X,1)

            bestPAPR = inf;

            for n = 1:Param

                phaseSeq = 2*randi([0 1],1,N_fft)-1;
                x = ifft(ifftshift(X(k,:).*phaseSeq),N_fft);

                PAPR = max(abs(x).^2)/mean(abs(x).^2);

                if PAPR < bestPAPR
                    bestPAPR = PAPR;
                    bestSignal = x;
                end
            end

            tx_out(k,:) = bestSignal;

        end

    case 4
        NumBlocks = Param;

        block_idx = cell(1,NumBlocks);

        for b = 1:NumBlocks
            block_idx{b} = active_idx(b:NumBlocks:end);
        end

        phaseComb = dec2bin(0:2^(NumBlocks-1)-1,NumBlocks-1)-'0';
        phaseComb = 2*phaseComb-1;

        for k = 1:size(X,1)

            bestPAPR = inf;

            for n = 1:size(phaseComb,1)

                X_pts = zeros(1,N_fft);

                for b = 1:NumBlocks

                    if b == 1
                        phase = 1;
                    else
                        phase = phaseComb(n,b-1);
                    end

                    X_pts(block_idx{b}) = X(k,block_idx{b})*phase;

                end

                x = ifft(ifftshift(X_pts),N_fft);

                PAPR = max(abs(x).^2)/mean(abs(x).^2);

                if PAPR < bestPAPR
                    bestPAPR = PAPR;
                    bestSignal = x;
                end
            end

            tx_out(k,:) = bestSignal;

        end

end

end
