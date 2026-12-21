function L = audit_limits(root,out)
% S1、Oz 单通道。输入目录含 S1.mat 和 Freq_Phase.mat。
base = fileparts(mfilename('fullpath'));
if nargin<1 || isempty(root), root=fullfile(base,'data'); end
if nargin<2 || isempty(out), out=fullfile(base,'results'); end
if ~isfolder(out), mkdir(out); end
file=fullfile(root,'S1.mat');
if ~isfile(file) && isfile(fullfile(base,'prepare_data.m'))
    [~,file]=prepare_data(root,out);
end
D=load(file,'data'); F=load(fullfile(root,'Freq_Phase.mat'),'freqs');
[f,idx]=sort(F.freqs(:));
assert(max(abs(f-(8:.2:15.8)'))<1e-7);
x=reshape(permute(D.data(62,:,idx,:),[2 3 4 1]),1500,40,6);
[b,a]=butter(4,[5 40]/125,'bandpass');
y=reshape(filtfilt(b,a,x(:,:)),1500,40,6);
Z=bins(y(126:1375,:,:));
[~,p]=runCV(Z,Z);
L.pred=p;
L.target=table(f,sum(p==(1:40)',2),'VariableNames',{'Hz','HitsOf6'});
% 5 秒窗右移会包含极短的空屏段，再用 4 秒窗作对照。
rows=[];
for sec=[5 4]
    t=125+(1:sec*250);
    ref=bins(y(t,:,:));
    for lag=0:3
        test=bins(y(t+lag,:,:));
        [n,~,amp]=runCV(ref,test);
        both=runCV(test,test);
        rows(end+1,:)=[sec lag*4 n both amp];
    end
end
L.timing=array2table(rows,'VariableNames', ...
    {'Seconds','LagMs','TestOnly','BothShifted','TestOnlyNoPhase'});
% 每种时长都重新校准，比较整段滤波与只在分析窗内滤波。
rows=[];
for sec=1:5
    t=125+(1:sec*250);
    full=bins(y(t,:,:)); raw=x(t,:,:);
    crop=bins(reshape(filtfilt(b,a,raw(:,:)),numel(t),40,6));
    rows(end+1,:)=[sec runCV(full,full) runCV(crop,crop)];
end
L.window=array2table(rows,'VariableNames', ...
    {'Seconds','FilterWhole','FilterCrop'});
% 留出一轮，枚举其余五轮中所有含 m 轮的校准子集。
rows=[];
for m=1:5
    counts=[];
    for held=1:6
        choices=nchoosek(setdiff(1:6,held),m);
        for k=1:size(choices,1)
            p=decide(Z(:,:,choices(k,:)),Z(:,:,held));
            counts(end+1)=nnz(p==1:40);
        end
    end
    rows(end+1,:)=[m 40*m numel(counts) mean(counts)*100/40];
end
L.calibration=array2table(rows,'VariableNames', ...
    {'Blocks','CalibrationTrials','Splits','MeanPct'});
% 测试集固定为第 4 至 6 轮，共 120 条，校准集从第 1 轮起。
rows=[];
for m=1:3
    n=0;
    for held=4:6
        n=n+nnz(decide(Z(:,:,1:m),Z(:,:,held))==1:40);
    end
    rows(end+1,:)=[m n n/120*100];
end
L.chronological=array2table(rows,'VariableNames', ...
    {'FirstBlocks','HitsOf120','AccuracyPct'});
for key=["timing","window","calibration","chronological","target"]
    writetable(L.(key),fullfile(out,"limits_"+key+".csv"));
end
end
function Z=bins(X)
Y=fft(X,1250,1)*2/size(X,1);
Z=Y([41:80 81:2:159],:,:);
end
function [n,p,nAmp]=runCV(train,test)
p=zeros(40,6); q=p;
for r=1:6
    [i,j]=decide(train(:,:,setdiff(1:6,r)),test(:,:,r));
    p(:,r)=i'; q(:,r)=j';
end
n=nnz(p==(1:40)'); nAmp=nnz(q==(1:40)');
end
function [p,q]=decide(train,x)
B=max(median(abs(reshape(train,80,[])),2),eps);
idx=sub2ind([80 40],1:80,[1:40 1:40]);
z=reshape(train,3200,[]);
P=angle(mean(exp(1i*angle(z(idx,:))),2));
U=abs(x)./B; V=U.*cos(angle(x)-P);
[~,p]=max(V(1:40,:)+V(41:80,:),[],1);
[~,q]=max(U(1:40,:)+U(41:80,:),[],1);
end
