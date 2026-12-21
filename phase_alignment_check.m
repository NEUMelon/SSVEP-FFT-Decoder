function [F,J,D] = phase_alignment_check(root,out)
% S1，Oz，5 秒窗。运行后得到固定偏移、随机偏移和逐条复核表。
base=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(root), root=fullfile(base,'data'); end
if nargin<2 || isempty(out), out=fullfile(base,'results'); end
if ~isfolder(out), mkdir(out); end
file=fullfile(root,'S1.mat');
if ~isfile(file) && isfile(fullfile(base,'prepare_data.m'))
    [~,file]=prepare_data(root,out);
end
d=load(file,'data'); a=load(fullfile(root,'Freq_Phase.mat'));
[f,idx]=sort(a.freqs(:));
assert(max(abs(f-(8:.2:15.8)'))<1e-7);
x=reshape(permute(d.data(62,:,idx,:),[2 3 4 1]),1500,40,6);
[b,a]=butter(4,[5 40]/125,'bandpass');
y=reshape(filtfilt(b,a,x(:,:)),1500,40,6);
lags=-3:3; t=126:1375; z=zeros(80,40,6,9);
% 额外测试 ±16 ms，补偿候选始终限于 ±12 ms。
for k=1:9
    w=fft(y(t+k-5,:,:),[],1)/625;
    z(:,:,:,k)=w([41:80 81:2:159],:,:);
end
fixed=[]; detail=[]; trials=[]; cut=zeros(6,1);
for r=1:6
    cal=z(:,:,setdiff(1:6,r),5);
    m=fit(cal,f,lags);
    % 内层再留一轮。仅用校准数据计算一致性下限。
    vals=[];
    for k=1:5
        tmp=fit(cal(:,:,setdiff(1:5,k)),f,lags);
        [~,rho]=choose(evidence(tmp,cal(:,:,k)),0);
        vals=[vals rho];
    end
    cut(r)=min(vals);
    % 预先算好各条记录在不同截窗起点的分数以便重复抽样。
    for k=1:9
        E{r,k}=evidence(m,z(:,:,r,k));
    end
end
for k=1:9
    n=zeros(6,1); used=0;
    for r=1:6
        [p,rho,j,ok]=choose(E{r,k},cut(r));
        n=n+sum(p==(1:40),2); used=used+nnz(ok);
        hz=reshape(f(p(:)),size(p))';
        trials=[trials;repmat([(k-5)*4 r],40,1) f hz ...
            rho' repmat(cut(r),40,1) ok' (j'-4)*4];
        if k==7 && r==6
            % 评分结束后，查看第 6 轮 12 Hz 记录的两个候选。
            s=E{r,k}.S;
            detail=[lags'*4 squeeze(s(21,21,:)) squeeze(s(12,21,:))];
        end
    end
    fixed=[fixed;(k-5)*4 n' used];
end
% 各试次独立抽取偏移，所有方法共用相同的 100 套抽样。
stream=RandStream('mt19937ar','Seed',1221);
random=[];
for span=1:3
    for rep=1:100
        n=zeros(6,1); used=0;
        for r=1:6
            sel=4-span+randi(stream,2*span+1,1,40);
            e=E{r,5};
            for k=unique(sel)
                cols=sel==k;
                e.S(:,cols,:)=E{r,k}.S(:,cols,:);
                e.plain(:,cols,:)=E{r,k}.plain(:,cols,:);
            end
            [p,~,~,ok]=choose(e,cut(r));
            n=n+sum(p==(1:40),2); used=used+nnz(ok);
        end
        random=[random;span*4 rep n' used];
    end
end
keys=["Amp","Original","Relative","Single","Shared","Adaptive"];
F=array2table(fixed,'VariableNames',["Shift_ms",keys,"UseShared"]);
J=array2table(random,'VariableNames', ...
    ["MaxJitter_ms","Repeat",keys,"UseShared"]);
D=array2table(trials,'VariableNames', ...
    ["Shift_ms","Block","TrueHz",keys+"Hz","Ratio","Cutoff", ...
    "UseShared","SharedLag_ms"]);
C=array2table(detail,'VariableNames', ...
    ["AssumedLag_ms","Score12Hz","Score10_2Hz"]);
writetable(F,fullfile(out,'phase_fixed.csv'));
writetable(J,fullfile(out,'phase_jitter.csv'));
writetable(D,fullfile(out,'phase_trials.csv'));
writetable(C,fullfile(out,'phase_case.csv'));
end

function m=fit(z,f,lags)
m.B=max(median(abs(reshape(z,80,[])),2),eps);
idx=sub2ind([80 40],1:80,[1:40 1:40]);
w=reshape(z,3200,[]);
on=angle(w(idx,:));
m.P=angle(mean(exp(1i*on),2));
psi=on(41:80,:)-2*on(1:40,:);
m.Q=angle(mean(exp(1i*psi),2));
m.phase=m.P+2*pi*[f;2*f]*lags/250;
end

function e=evidence(m,x)
% 每列独立评分。预测函数不接收测试标签或人为设置的偏移。
a=abs(x)./m.B;
amp=a(1:40,:)+a(41:80,:);
psi=angle(x(41:80,:))-2*angle(x(1:40,:));
rel=amp.*(1+cos(psi-m.Q))/2;
e.plain=cat(3,amp,rel);
e.S=zeros(40,size(x,2),7);
for k=1:7
    v=real(x.*exp(-1i*m.phase(:,k)))./m.B;
    e.S(:,:,k)=v(1:40,:)+v(41:80,:);
end
end

function [p,rho,j,ok]=choose(e,cut)
s=e.S;
% 前四种判据逐条识别。第五、六种使用同轮另外 39 条记录。
[~,a]=max(e.plain(:,:,1),[],1);
[~,b]=max(s(:,:,4),[],1);
[~,c]=max(e.plain(:,:,2),[],1);
[~,best]=max(s,[],1);
[~,d]=max(max(s,[],3),[],1);
top=squeeze(max(s,[],1));
% 每行减去当前记录的贡献，保证它不参与偏移和分支选择。
tot=sum(top,1)-top;
v=max(top,[],2);
[u,j]=max(tot,[],2);
rho=(u./max(sum(v)-v,eps))';
ok=rho>=cut; j=j';
pred=reshape(best,size(top));
h=pred(sub2ind(size(top),1:size(top,1),j));
adaptive=d; adaptive(ok)=h(ok);
p=[a;b;c;d;h;adaptive];
end
