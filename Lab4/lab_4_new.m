мяу1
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

% Количество реализаций для усреднения PAPR и CCDF
NumPAPRavg = 10;

% Параметры 
NumSC_list = [256 512 800 1200 1600 1800];
ClipLevel_list = [1 2 3];
Iterations_list = [1 2 3 5 10];
Nslm_list = [1 2 4 8 16];
NumBlocks_list = [2 4 8];

% 1 - количество поднесущих
% 2 - уровень клиппирования
% 3 - количество итераций
% 4 - количество последовательностей SLM
% 5 - количество блоков PTS

Research = 5;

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

tx_results = cell(length(ParamList),1);
PAPR_results = zeros(length(ParamList),length(z));
PSD_results = zeros(length(ParamList),N_fft);
PSD_before_filter_sum = zeros(length(ParamList),N_fft);
CCDF_original_count = zeros(1,length(z));
P_original_sum = zeros(1,N_fft);

% Статистика порога клиппирования
ClipThreshold_sum = zeros(length(ParamList),1);
ClipThreshold_min = inf(length(ParamList),1);
ClipThreshold_max = zeros(length(ParamList),1);

for MC = 1:NumPAPRavg

    % Источник и Mapper
    data = randi([0 M-1],N_symbols,max(NumSC_list));
    modData = qammod(data,M,'UnitAveragePower',true);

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

        % Выбор параметров алгоритма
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

        [tx_reduced,tx_before_filter] = reducePAPR(X,tx_original,active_idx,N_fft,guard,Algorithm,Param,Iter);
        tx_results{m} = tx_reduced;

        % Для исследования уровня клиппирования (Research = 2)
        if Research == 2

            % Порог для каждого OFDM-символа
            A = Param*sqrt(mean(abs(tx_original).^2,2));

            ClipThreshold_sum(m) = ClipThreshold_sum(m)+sum(A);
            ClipThreshold_min(m) = min(ClipThreshold_min(m),min(A));
            ClipThreshold_max(m) = max(ClipThreshold_max(m),max(A));

        end

        % PAPR и CCDF

        % Мгновенная мощность 
        P_inst = abs(tx_reduced).^2;
        % Средняя мощность 
        P_average = mean(P_inst,2);
        PAPR_inst = P_inst ./ P_average;
        PAPR = 10*log10(max(PAPR_inst,[],2));

        for k = 1:length(z)
            PAPR_results(m,k) = PAPR_results(m,k) + sum(PAPR > z(k));
        end

        % PSD после фильтрации

        signal = reshape(tx_reduced.',1,[]);
        [P,f] = pwelch(signal,[],[],N_fft,1,'centered');

        % Усреднение 
        PSD_results(m,:) = PSD_results(m,:) + P.';

        % PSD до фильтрации

        if Research == 2 || Research == 3

            signal_before_filter = reshape(tx_before_filter.',1,[]);
            [P_before_filter,~] = pwelch(signal_before_filter,[],[],N_fft,1,'centered');
            PSD_before_filter_sum(m,:) = PSD_before_filter_sum(m,:) + P_before_filter.';

        end

    end

    % Исходный OFDM 

    if Research ~= 1

        guard = (N_fft-NumSC)/2;
        active_idx = guard+1:N_fft-guard;

        X = zeros(N_symbols,N_fft);
        X(:,active_idx) = modData(:,1:NumSC);
        tx_original = ifft(ifftshift(X,2),N_fft,2);

        % Мгновенная мощность 
        P_inst_original = abs(tx_original).^2;
        % Средняя мощность 
        P_average_original = mean(P_inst_original,2);
        % PAPR исходного OFDM
        PAPR_inst_original = P_inst_original ./ P_average_original;
        PAPR_original = 10*log10(max(PAPR_inst_original,[],2));

        for k = 1:length(z)
            CCDF_original_count(k) = CCDF_original_count(k) + sum(PAPR_original > z(k));
        end

        % PSD исходного OFDM
        [P_original,f] = pwelch(reshape(tx_original.',1,[]),[],[],N_fft,1,'centered');
        P_original_sum = P_original_sum + P_original.';

    end

end

TotalSymbols = NumPAPRavg*N_symbols;
% CCDF 
PAPR_results = PAPR_results/TotalSymbols;
% CCDF исходного OFDM
if Research ~= 1
    CCDF_original = CCDF_original_count/TotalSymbols;
end

% Усреднение PSD в линейной шкале
PSD_results = PSD_results/NumPAPRavg;
% PSD после фильтрации в dB
PSD_results_dB = 10*log10(PSD_results);

% PSD до фильтрации
if Research == 2 || Research == 3
    PSD_before_filter = PSD_before_filter_sum/NumPAPRavg;
    PSD_before_filter_dB = 10*log10(PSD_before_filter);
end

if Research == 2
    ClipThreshold_avg = ClipThreshold_sum/(NumPAPRavg*N_symbols);
end

if Research ~= 1
    P_original_avg = P_original_sum/NumPAPRavg;
    P_original_dB = 10*log10(P_original_avg);
end

ParamLabels = strings(1,length(ParamList));

for m = 1:length(ParamList)

    if Research == 2

        ParamLabels(m) = sprintf('ClipLevel = %.1f, Aср = %.4f',ParamList(m),ClipThreshold_avg(m));

    elseif Research == 3

        ParamLabels(m) = sprintf('Итераций = %g',ParamList(m));

    else

        ParamLabels(m) = string(ParamList(m));

    end

end

%% Графики CCDF

figure;
hold on;

if Research ~= 1
    semilogy(z,max(CCDF_original,1/TotalSymbols),'k','LineWidth',1.5);
end

for m = 1:length(ParamList)

    semilogy(z,max(PAPR_results(m,:),1/TotalSymbols),'LineWidth',1.5);

end

set(gca,'YScale','log');
ylim([1/TotalSymbols 1]);

grid on;
xlabel('PAPR, dB');
ylabel('CCDF');

if Research == 1
    legend(string(ParamList),'Location','best');
else
    legend(["Исходный OFDM",ParamLabels],'Location','best');
end

title('CCDF пик-фактора OFDM');

%% Графики PSD

if Research == 2 || Research == 3

    figure;
    hold on;

    % Спектр исходного OFDM
    plot(f,P_original_dB,'k','LineWidth',1.5);

    legendLabels = strings(1,1+2*length(ParamList));
    legendLabels(1) = "Исходный OFDM";

    for m = 1:length(ParamList)

        % Спектр до фильтрации
        plot(f,PSD_before_filter_dB(m,:),'--','LineWidth',1.2);
        % Спектр после фильтрации
        plot(f,PSD_results_dB(m,:),'LineWidth',1.5);

        if Research == 2

            legendLabels(2*m) = sprintf('До фильтрации, Aср = %.4f',ClipThreshold_avg(m));
            legendLabels(2*m+1) = sprintf('После фильтрации, Aср = %.4f',ClipThreshold_avg(m));

        else

            legendLabels(2*m) = sprintf('До фильтрации, итераций = %g',ParamList(m));
            legendLabels(2*m+1) = sprintf('После фильтрации, итераций = %g',ParamList(m));

        end

    end

    grid on;
    xlabel('Частота');
    ylabel('PSD, dB');

    legend(legendLabels,'Location','best');

    title('Спектральная плотность мощности');

end

%% BER

if Research == 2 || Research == 3

    NumBERavg = 10;

    BER = zeros(length(ParamList)+1,length(EbN0_dB));

    for n = 1:length(EbN0_dB)

        EbN0 = 10^(EbN0_dB(n)/10);
        noisePower_freq = 1/(log2(M)*EbN0);
        noisePower_time = noisePower_freq/N_fft;
        ErrorCount = zeros(length(ParamList)+1,1);
        TotalBits = 0;

        for avg = 1:NumBERavg

            data = randi([0 M-1],N_symbols,NumSC);
            modData = qammod(data,M,'UnitAveragePower',true);

            % Формирование OFDM
            guard = (N_fft-NumSC)/2;
            active_idx = guard+1:N_fft-guard;
            X = zeros(N_symbols,N_fft);
            X(:,active_idx) = modData;
            tx_original = ifft(ifftshift(X,2),N_fft,2);

            % Исходный сигнал
            tx_list = cell(length(ParamList)+1,1);
            tx_list{1} = tx_original;

            for m = 1:length(ParamList)

                if Research == 2
                    Param = ParamList(m);
                    Iter = 1;
                else
                    Param = ClipLevel;
                    Iter = ParamList(m);
                end

                tx_list{m+1} = reducePAPR(X,tx_original,active_idx,N_fft,guard,Algorithm,Param,Iter);

            end

            % Добавление AWGN
            noise = sqrt(noisePower_time/2)*(randn(size(tx_original))+1j*randn(size(tx_original)));
            TotalBits = TotalBits + numel(data)*log2(M);

            % BER для исходного и обработанных сигналов
            for m = 1:length(tx_list)

                rx = tx_list{m}+noise;
                Y = fftshift(fft(rx,N_fft,2),2);
                rxData = Y(:,active_idx);

                % Демодуляция
                rxSymbols = qamdemod(rxData,M,'UnitAveragePower',true);

                % Подсчет битовых ошибок
                numErrors = biterr(data,rxSymbols,log2(M));
                ErrorCount(m) = ErrorCount(m)+numErrors;

            end

        end

        % BER после усреднения
        BER(:,n) = ErrorCount/TotalBits;

    end

    %% График BER

    figure;
    semilogy(EbN0_dB,BER(1,:),'k','LineWidth',1.5);
    hold on;

    for m = 1:length(ParamList)
        semilogy(EbN0_dB,BER(m+1,:),'LineWidth',1.5);
    end

    grid on;
    xlabel('E_b/N_0, dB');
    ylabel('BER');

    legend(["Исходный OFDM",ParamLabels],'Location','best');

    title('Помехоустойчивость OFDM');

end

%% Функция снижения PAPR

function [tx_out,tx_before_filter] = reducePAPR(X,tx,active_idx,N_fft,guard,Algorithm,Param,Iterations)

tx_out = zeros(size(tx));
tx_before_filter = zeros(size(tx));

switch Algorithm

    case 1

        tx_out = tx;
        tx_before_filter = tx;

    case 2

        tx_out = tx;

        for it = 1:Iterations

            for k = 1:size(tx,1)

                x = tx_out(k,:);

                % Расчёт порога клиппирования
                A = Param*sqrt(mean(abs(x).^2));

                % Клиппирование сигнала
                x(abs(x)>A) = A.*exp(1j*angle(x(abs(x)>A)));

                % Сигнал после клиппирования, до фильтрации
                tx_before_filter(k,:) = x;

                % Переход в частотную область
                X_clip = fftshift(fft(x,N_fft));

                % Удаление составляющих за пределами полосы
                X_clip(1:guard) = 0;
                X_clip(N_fft-guard+1:end) = 0;

                % Обратное преобразование
                tx_out(k,:) = ifft(ifftshift(X_clip),N_fft);

            end

        end

    case 3

        for k = 1:size(X,1)

            bestPAPR = inf;

            for n = 1:Param

                phaseSeq = 2*randi([0 1],1,N_fft)-1;
                x = ifft(ifftshift(X(k,:).*phaseSeq),N_fft);

                % PAPR 
                P_inst = abs(x).^2;
                P_average = mean(P_inst);
                PAPR = max(P_inst)/P_average;

                if PAPR < bestPAPR
                    bestPAPR = PAPR;
                    bestSignal = x;
                end

            end

            tx_out(k,:) = bestSignal;

        end

        tx_before_filter = tx_out;

    case 4

        NumBlocks = Param;
        block_idx = cell(1,NumBlocks);

        for b = 1:NumBlocks
            block_idx{b} = active_idx(b:NumBlocks:end);
        end

        phaseComb = dec2bin(0:2^(NumBlocks-1)-1,NumBlocks-1)-'0';

        % Из 0 и 1 в -1 и 1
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

                % PAPR 
                P_inst = abs(x).^2;
                P_average = mean(P_inst);

                PAPR = max(P_inst)/P_average;

                if PAPR < bestPAPR
                    bestPAPR = PAPR;
                    bestSignal = x;
                end

            end

            tx_out(k,:) = bestSignal;

        end

        tx_before_filter = tx_out;

end

end
