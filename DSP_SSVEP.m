function R = DSP_SSVEP(root,out)
% SSVEP 频谱分析、Oz 六折识别与 64 个独立单通道对比。
% 默认使用 data 目录，输出至 results。可传入输入、输出目录。
if nargin<1, root=[]; end
if nargin<2, out=[]; end
[root,file,out] = prepare_data(root,out);
D = load(file,'data');
assert(isequal(size(D.data),[64 1500 40 6]));
assert(all(isfinite(D.data),'all'));
L = load(fullfile(root,'Freq_Phase.mat'));
[f,id] = sort(L.freqs(:));
assert(max(abs(f-(8:0.2:15.8)')) < 1e-8);
fid = fopen(fullfile(root,'64-channels.loc'));
C = textscan(fid,'%f %f %f %s'); fclose(fid);
names = string(C{4});
assert(isequal(C{1},(1:64)'));
oz = find(names=="Oz"); fz = find(names=="FZ");
assert(oz==62 && fz==10);
fs = 250; seg = 126:1375; N = numel(seg);
t = (0:N-1)'/fs; freq = (0:N/2)'*fs/N;
idx = round(f*N/fs)+1; idx2 = 2*idx-1;
j = find(abs(f-10)<1e-8); m = find(abs(f-12.6)<1e-8);
% 每一列对应一个通道、一个目标和一次重复。
X = permute(D.data(:,:,id,:),[2 1 3 4]); clear D
X = reshape(X,1500,[]);
raw = amp(X(seg,:));                  % 先计算未滤波频谱
[b,a] = butter(4,[5 40]/(fs/2),'bandpass');
Y = filtfilt(b,a,X);                  % 保留两端的缓冲段
A = amp(Y(seg,:));
X = reshape(X(seg,:),N,64,40,6);
Y = reshape(Y(seg,:),N,64,40,6);
[~,u] = max(raw(idx,:,:,:),[],1);
[~,v] = max(A(idx,:,:,:),[],1);
u = squeeze(u); v = squeeze(v);
[~,w] = max(A(idx,:,:,:)+A(idx2,:,:,:),[],1);
w = squeeze(w);
B = mean(A,4);                       % 每次先取幅值再平均
[~,z] = max(B(idx,:,:),[],1); z = squeeze(z);
truth = 1:40;
hit = v==truth; joint = w==truth;
count = @(M) sum(M,[2 3]);
F1 = zeros(64,40,6); F2 = F1;
for q = 1:40
    F1(:,q,:) = reshape(A(idx(q),:,q,:),64,1,6);
    F2(:,q,:) = reshape(A(idx2(q),:,q,:),64,1,6);
end
R.channels = table(names,mean(F1,[2 3]),mean(F2,[2 3]), ...
    count(hit),count(z==truth),count(joint),'VariableNames', ...
    {'Channel','A1_uV','A2_uV','Single','Mean6','Joint'});
R.targets = table(id,f,mean(F1(oz,:,:),3)',mean(F2(oz,:,:),3)', ...
    sum(hit(oz,:,:),3)',f(z(oz,:)),sum(joint(oz,:,:),3)', ...
    'VariableNames',{'ID','Hz','A1_uV','A2_uV','Single', ...
    'Peak6_Hz','Joint'});
R.trials = table((1:6)',squeeze(F1(oz,j,:)),squeeze(F2(oz,j,:)), ...
    f(squeeze(v(oz,j,:))),f(squeeze(w(oz,j,:))), ...
    'VariableNames',{'Block','A10','A20','Peak','Joint'});
bands = [0.2 3.8;8 15.8;45 100];
rr = zeros(3,2);
for q = 1:3
    k = freq>=bands(q,1) & freq<=bands(q,2);
    rmsBand = @(S) sqrt(sum(S(k,oz,:,:).^2,1)/2);
    rr(q,:) = [median(rmsBand(raw),'all') median(rmsBand(A),'all')];
end
R.rms = [bands rr];
R.compare = [count(u(oz,:,:)==truth), ...
    nnz(~hit(oz,:,:) & joint(oz,:,:)), ...
    nnz(hit(oz,:,:) & ~joint(oz,:,:))];
R.rawPP = [range(X(:,fz,j,1)) range(X(:,oz,j,1)) ...
    range(X(:,oz,m,1)) range(Y(:,oz,j,1))];
R.byBlock = reshape(sum(hit(oz,:,:),2),1,6);
R.jointBlock = reshape(sum(joint(oz,:,:),2),1,6);
R.case12 = [A([54 107],oz,21,3) A([61 121],oz,21,3)];
R.wrong = f(v(oz,:,:)); R.wrong(hit(oz,:,:)) = NaN;
R.check = [raw([2 51 101],oz,j,1) A([2 51 101],oz,j,1)];
R.frequent = nnz(ismember(R.wrong,[10.4 10.6]));
R.gain = 40*log10(abs(freqz(b,a,[2 8 10 31.6 50],fs)));
writetable(R.channels,fullfile(out,'channels.csv'));
writetable(R.targets,fullfile(out,'targets.csv'));
writetable(R.trials,fullfile(out,'trials10.csv'));
disp(R.channels([10 28 48 56 61:64],:)); disp(R.trials)
disp(R.rms); disp(R.compare); disp(R.check); disp(R.gain);
% 按区组检验 Oz 的六种判据
R.cv = compareRules(squeeze(Y(:,oz,:,:)),out);
% 每个通道独立校准和识别，不融合电极信号
R.byChannel = channelCheck(Y,R.channels,out);
assert(R.byChannel.Full(oz)==R.cv.metrics.Correct(6));
% 保存绘图数据，方便复核
x10 = X(:,oz,j,1); y10 = Y(:,oz,j,1);
p10 = raw(:,oz,j,1); q10 = A(:,oz,j,1); q4 = A(:,oz,j,4);
map = squeeze(B(idx,oz,:))';
p8 = B(:,oz,1); p126 = B(:,oz,m);
save(fullfile(out,'summary.mat'),'R','t','freq','x10','y10', ...
    'p10','q10','q4','p8','p126','map','f','v','w','u','F1','F2');
% 图 1　同一试次的通道比较和同一通道的刺激比较
blue = [0.03 0.34 0.59]; red = [0.78 0.29 0.09];
gray = [0.38 0.44 0.51]; teal = [0 0.47 0.44];
g = canvas(520); tiledlayout(3,1,'TileSpacing','compact');
for r = 1:3
    ch = [fz oz oz]; jj = [j j m];
    c = [gray;blue;teal]; nexttile
    plot(t,X(:,ch(r),jj(r),1),'Color',c(r,:),'LineWidth',1);
    title(sprintf('%s    %.1f Hz',names(ch(r)),f(jj(r))));
    ylabel('电位 (μV)'); xlim([0 5]); ylim([-26 26]); grid on
end
xlabel('刺激开始后的时间 (s)'); output(g,out,1);
% 图 2　同一段数据滤波前后的时域、频域比较
g = canvas(490); tiledlayout(2,1,'TileSpacing','compact');
nexttile; plot(t,x10,'Color',gray); hold on
plot(t,y10,'Color',blue,'LineWidth',1); grid on; xlim([0 5]);
ylim([-26 32]);
xlabel('刺激开始后的时间 (s)'); ylabel('电位 (μV)');
legend('原始','滤波后','Orientation','horizontal','Box','off');
nexttile; plot(freq,p10,'Color',gray,'LineWidth',1.5); hold on
plot(freq,q10,'Color',blue,'LineWidth',1.3);
plot([10 20],q10([51 101]),'o','MarkerFaceColor',red, ...
    'MarkerEdgeColor',red);
text([10.7 20.7],q10([51 101]),{'10 Hz','20 Hz'});
grid on; xlim([0 50]); ylim([0 4.2]);
xlabel('频率 (Hz)'); ylabel('单边幅值 (μV)'); output(g,out,2);
% 图 3　40 类刺激的六次平均幅度谱
g = canvas(530);
imagesc(f,f,map); axis xy; colormap(parula(256)); hold on
cb = colorbar; cb.Label.String = '平均幅值 (μV)';
xlabel('脑电频率 (Hz)'); ylabel('刺激频率 (Hz)');
xticks(8:15); yticks(8:15); output(g,out,3);
% 图 4　同为 10 Hz 刺激，第 1 次与第 4 次的频谱
g = canvas(340);
plot(freq,q10,'Color',blue,'LineWidth',1.8); hold on
plot(freq,q4,'Color',red,'LineWidth',1.8); xlim([8 15.8]);
ylim([0 5.3]);
xlabel('频率 (Hz)'); ylabel('单边幅值 (μV)'); grid on
legend('第 1 次','第 4 次','Box','off'); output(g,out,4);
% 图 5　按通道比较 240 次中的匹配数
g = canvas(340); list = [fz 28 48 56 61 62 63 64];
val = count(hit); bar(val(list),'FaceColor',teal,'BarWidth',.62);
xticks(1:8); xticklabels(names(list)); ylim([0 120]);
ylabel('匹配次数'); grid on; set(gca,'XGrid','off');
text(1:8,val(list)+6,string(val(list)), ...
    'HorizontalAlignment','center');
output(g,out,5);
% 图 6　两个极端条件下的基频和二次谐波
g = canvas(335);
plot(freq,p8,'Color',red,'LineWidth',1.7); hold on
plot(freq,p126,'Color',blue,'LineWidth',1.7);
ylim([0 3.6]); xlim([6 28]); grid on; xticks(6:2:28)
xlabel('频率 (Hz)'); ylabel('平均幅值 (μV)');
legend('8.0 Hz 刺激','12.6 Hz 刺激','Box','off'); output(g,out,6);
% 图 7　每个电极单独识别，共用 0–100% 色标。
plot_electrodes(R.byChannel,C{2},C{3},fullfile(out,'fig07.png'));
end

function A = amp(X)
N = size(X,1); A = abs(fft(X,[],1))/N;
A = A(1:N/2+1,:); A(2:end-1,:) = 2*A(2:end-1,:);
A = reshape(A,N/2+1,64,40,6);
end

function g = canvas(h)
g = figure('Visible','off','Color','w','Position',[40 40 870 h]);
if isprop(g,'Theme'), theme(g,'light'); end
if ispc, font='Microsoft YaHei';
elseif ismac, font='PingFang SC';
else, font='Noto Sans CJK SC';
end
set(g,'DefaultAxesFontName',font, ...
    'DefaultTextFontName',font, ...
    'DefaultAxesFontSize',13,'DefaultTextFontSize',13, ...
    'DefaultAxesBox','off','DefaultAxesTickDir','out');
end

function output(g,out,i)
name = fullfile(out,sprintf('fig%02d.png',i));
exportgraphics(g,name,'Resolution',240); close(g)
end

function C = compareRules(x,out)
% x 为 1250 点的 Oz 闪烁期信号，按目标、区组排列
Z = fft(x,[],1)/625; Z = Z(1:201,:,:);
k = (41:80)'; h = 2*k-1;
a = abs(Z(k,:,:)); b = abs(Z(h,:,:));
% 维度依次为候选频率、测试试次、区组、评分规则。
S = zeros(40,40,6,6);
S(:,:,:,1) = a; S(:,:,:,2) = a+b;
S(:,:,:,3) = a./nearby(Z,k)+b./nearby(Z,h);
for r = 1:6
    train = Z(:,:,setdiff(1:6,r));
    [B,P] = calibrate(train,k,h);
    C.B(:,:,r) = B; C.P(:,:,r) = P;
    [S(:,:,r,4),S(:,:,r,5),S(:,:,r,6)] = ...
        predictScores(Z(:,:,r),B,P,k,h);
end
% 第 1 维为候选。各试次独立取最大值，随后核对标签。
[~,p] = max(S,[],1);
p = reshape(p,40,6,6); hit = p==(1:40)';
C.scores = S; C.pred = p;
C.byBlock = squeeze(sum(hit,1))';
n = @(u) reshape(sum(u,[1 2]),[],1);
label = ["Fund";"Joint";"Local";"Norm";"Phase";"Both"];
C.metrics = table(label,n(hit),n(~hit & p==13), ...
    n(~hit & p==14),n(hit(13,:,:)),n(hit(14,:,:)), ...
    'VariableNames',{'Rule','Correct','FP104','FP106', ...
    'TP104','TP106'});
% 沿时间顺序用前三个区组校准，后三个区组复核
[B,P] = calibrate(Z(:,:,1:3),k,h);
for r = 4:6
    [~,~,s] = predictScores(Z(:,:,r),B,P,k,h);
    [~,row] = max(s,[],1);
    C.forward(:,r-3) = row';
end
hz = @(u) round(8+0.2*(u(:)-1),1);
T = array2table([repelem((1:6)',40), ...
    repmat(hz(1:40),6,1),hz(p(:,:,1)),hz(p(:,:,2)), ...
    hz(p(:,:,3)),hz(p(:,:,4)),hz(p(:,:,5)),hz(p(:,:,6))], ...
    'VariableNames',["Block";"TargetHz";label]');
writetable(T,fullfile(out,'predictions.csv'));
writetable(C.metrics,fullfile(out,'comparison.csv'));
disp(C.metrics); disp(C.byBlock)
end

function b = nearby(Z,k)
% 同一试次左右各 5 个 FFT 频点的平均幅值
b = zeros(size(Z(k,:,:)));
for d = [-5:-1 1:5]
    b = b+abs(Z(k+d,:,:))/10;
end
b = max(b,eps);
end

function [B,P] = calibrate(train,k,h)
% 逐候选、逐谐波分别计算背景和同目标的圆平均相位
idx = [k h]; B = zeros(40,2); P = B;
for j = 1:2
    X = train(idx(:,j),:,:);
    B(:,j) = median(abs(X),[2 3]);
    for i = 1:40
        u = X(i,i,:);
        P(i,j) = angle(mean(u./max(abs(u),eps),'all'));
    end
end
B = max(B,eps);
end

function T = channelCheck(Y,ch,out)
% 每次只取一个通道。每组 40 次试验，测试组不参与校准。
k = (41:80)'; h = 2*k-1; n = height(ch);
blk = zeros(n,6); normN = zeros(n,1);
for c = 1:n
    Z = fft(squeeze(Y(:,c,:,:)),[],1)/625;
    for r = 1:6
        train = Z(:,:,setdiff(1:6,r));
        [B,P] = calibrate(train,k,h);
        [sn,~,s] = predictScores(Z(:,:,r),B,P,k,h);
        [~,i] = max(sn,[],1); [~,j] = max(s,[],1);
        normN(c) = normN(c)+nnz(i==(1:40));
        blk(c,r) = nnz(j==(1:40));
    end
end
v = sum(blk,2);
T = table((1:n)',ch.Channel,ch.Single,ch.Joint,normN,v, ...
    240*ones(n,1),round(100*v/240,2),v-ch.Single, ...
    1+sum(v'>v,2),'VariableNames',{'Index','Channel', ...
    'Fund','Joint','Norm','Full','Trials','FullPct', ...
    'GainCount','Rank'});
for r = 1:6, T.("Block"+r) = blk(:,r); end
writetable(sortrows(T,{'Rank','Index'}), ...
    fullfile(out,'S1_channels_64.csv'));
end
