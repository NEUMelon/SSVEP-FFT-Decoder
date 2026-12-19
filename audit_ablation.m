function T = audit_ablation(root,out)
% 保留其余步骤，逐项移除二次谐波、归一化或相位加权。
% 默认使用 data 目录，输出至 results。可传入输入、输出目录。
if nargin<1, root=[]; end
if nargin<2, out=[]; end
[root,p,out] = prepare_data(root,out);
s=load(p,'data');
assert(isequal(size(s.data),[64,1500,40,6]));
channels=splitlines(strtrim(fileread(fullfile(root,'64-channels.loc'))));
assert(~isempty(regexp(strtrim(channels{62}),'^62\s+.*\sOz$','once')),'通道表与 S1 不符');
raw=reshape(double(s.data(62,:,:,:)),1500,40,6);
clear s
assert(all(isfinite(raw),'all'))
assert(size(unique(reshape(raw,1500,[])','rows'),1)==240,'发现重复波形');
L=load(fullfile(root,'Freq_Phase.mat'),'freqs');
f=L.freqs(:); % 保留原始目标编号，不按频率重排数据
assert(max(abs(sort(f)-(8:0.2:15.8)'))<1e-7);
[b,a]=butter(4,[5 40]/125,'bandpass');
seg=126:1375;
% 基频与二次谐波按原始目标编号对应。每条脑电单独滤波，取闪烁期。
Z=zeros(80,40,6);
bins=round([f;2*f]*5)+1;
for r=1:6
    for i=1:40
        y=filtfilt(b,a,raw(:,i,r));
        z=fft(y(seg))/625;
        Z(:,i,r)=z(bins);
    end
end
stream=RandStream('mt19937ar','Seed',919);
pred=zeros(40,6,4);
for held=1:6
    train=Z(:,:,setdiff(1:6,held));
    B=max(median(abs(reshape(train,80,[])),2),eps);
    phases=zeros(80,1);
    for j=1:80
        angles=angle(train(j,mod(j-1,40)+1,:));
        phases(j)=atan2(mean(sin(angles),'all'),mean(cos(angles),'all'));
    end
    order=randperm(stream,40);
    trials=Z(:,order,held);
    answer=zeros(40,4);
    for n=1:40
        answer(n,:)=classifyOne(trials(:,n),B,phases);
    end
    pred(order,held,:)=reshape(answer,40,1,4);
end
truth=repmat((1:40)',1,6);
hit=pred==truth;
count=squeeze(sum(hit,1))';
bothWrong=~hit(:,:,1)&~hit(:,:,2);
disp('rows: no second harmonic / no normalization / no phase / full');
disp('cols: B1-B6, total, percentage');
disp([count sum(count,2) sum(count,2)/2.4]);
fprintf('both wrong %d; wrong only without H2 %d; wrong only without normalization %d; both correct %d\n',...
    nnz(bothWrong),nnz(~hit(:,:,1)&hit(:,:,2)),nnz(hit(:,:,1)&~hit(:,:,2)),nnz(hit(:,:,1)&hit(:,:,2)));
for j=1:3
    fprintf('method %d: recovered by full %d, lost with full %d\n',j,nnz(~hit(:,:,j)&hit(:,:,4)),nnz(hit(:,:,j)&~hit(:,:,4)));
end
hz=reshape(f(pred(:)),240,4);
T=array2table([repelem((1:6)',40),f(truth(:)),hz,double(reshape(hit,240,4))],...
   'VariableNames',{'Block','TargetHz','NoHarmonic','NoNorm','NoPhase','Full', ...
                    'HitNoHarmonic','HitNoNorm','HitNoPhase','HitFull'});
T=sortrows(T,[1,2]);
writetable(T,fullfile(out,'ablation.csv'),'Encoding','UTF-8');
end

function answer=classifyOne(z,B,ref)
% 每列给 40 个候选打分。输入中没有待测标签、试次序号和轮次。
amp=abs(z);
weighted=amp.*cos(angle(z)-ref);
normAmp=amp./B;
fullParts=weighted./B;
joint=@(x)x(1:40)+x(41:80);
scores=[fullParts(1:40),joint(weighted),joint(normAmp),joint(fullParts)];
[~,answer]=max(scores,[],1);
end
