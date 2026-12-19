function [T,checks] = audit_Oz(root,out)
% 用逐条 DFT 投影独立复核 Oz 预测、截窗顺序、固定划分及标签重排。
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
% 用直接离散傅里叶投影求基频和二次谐波的复幅值，不调用原来的 FFT 代码。
bins=round([f;2*f]*5);
D=exp(-2i*pi*bins*(0:1249)/1250)/625;
Z=zeros(80,40,6); Zwin=Z;
for r=1:6
    for k=1:40
        x=raw(:,k,r);
        y=filtfilt(b,a,x);   % 每条记录独立处理，先滤整段再取 5 秒
        Z(:,k,r)=D*y(seg);
        Zwin(:,k,r)=D*filtfilt(b,a,x(seg)); % 严格只取 5 秒的对照
    end
end
state=rng; restore=onCleanup(@()rng(state));
rng(817,'twister');
[pred,runner,margin]=sixfold(Z);
[pwin,~,~]=sixfold(Zwin);
actual=repmat((1:40)',1,6);
hit=pred==actual;
fprintf('六轮判对次数 %s，每轮 40 次\n',mat2str(sum(hit,1)));
fprintf('完整离线处理 %d/240，%.2f%%\n',nnz(hit),100*nnz(hit)/240);
fprintf('先截取 5 秒再滤波 %d/240，%.2f%%\n',nnz(pwin==actual),100*nnz(pwin==actual)/240);
% 额外的固定分割，前三轮拟合一次，后三轮只做测试。
model=fitModel(Z(:,:,1:3));
later=zeros(40,3);
for r=4:6
    for k=randperm(40)
        later(k,r-3)=predictOne(model,Z(:,k,r));
    end
end
n=nnz(later==actual(:,4:6));
fprintf('固定前三轮训练，后三轮测试 %d/120，%.2f%%\n',n,n/1.2);
% 每个区组单独随机重排标签。训练和测试均保留每个类别一次。
% 独立重排会破坏跨区组的类别对应关系，随后重新做六折训练和测试。
N=100;
randomHits=zeros(N,1);
for i=1:N
    U=Z;
    for r=1:6
        U(:,:,r)=Z(:,randperm(40),r);
    end
    q=sixfold(U);
    randomHits(i)=nnz(q==actual);
end
fprintf('独立乱序标签 %d 次，平均判对 %.2f/240，平均准确率 %.2f%%\n',N,mean(randomHits),mean(randomHits)/2.4);
checks.cropFirst=nnz(pwin==actual);
checks.forward=n;
checks.permutationHits=randomHits;
T=table(repelem((1:6)',40),actual(:),f(actual(:)),f(pred(:)),double(hit(:)),f(runner(:)),margin(:),...
    'VariableNames',{'Block','TargetID','TargetHz','PredHz','Correct','RunnerUpHz','Margin'});
T=sortrows(T,[1 3]);
writetable(T,fullfile(out,'audit_predictions.csv'),'Encoding','UTF-8');
writetable(T(T{:,5}==0,:),fullfile(out,'errors.csv'),'Encoding','UTF-8');
writetable(table((1:N)',randomHits,100*randomHits/240,'VariableNames',{'Shuffle','Correct','AccuracyPct'}), ...
    fullfile(out,'permutations.csv'),'Encoding','UTF-8');
end

function [pred,runner,margin]=sixfold(Z)
pred=zeros(40,6); runner=pred; margin=pred;
for held=1:6
    model=fitModel(Z(:,:,setdiff(1:6,held)));
    order=randperm(40);
    examples=Z(:,order,held);
    answers=zeros(40,3);
    for n=1:40
        % 预测只接收校准结果和一条未知波形的 80 个频谱分量。
        [answers(n,1),answers(n,2),answers(n,3)]=predictOne(model,examples(:,n));
    end
    % 作答结束再还原记录顺序。
    pred(order,held)=answers(:,1);
    runner(order,held)=answers(:,2);
    margin(order,held)=answers(:,3);
end
end

function model=fitModel(train)
model.B=max(median(abs(reshape(train,80,[])),2),eps);
j=(1:80)'; k=mod(j-1,40)+1;
z=reshape(train,80*40,[]);
angles=angle(z(sub2ind([80,40],j,k),:));
model.ref=atan2(mean(sin(angles),2),mean(cos(angles),2));
end

function [best,next,delta]=predictOne(model,z)
v=(abs(z)./model.B).*cos(angle(z)-model.ref);
scores=v(1:40)+v(41:80);
[sorted,idx]=sort(scores,'descend');
best=idx(1); next=idx(2); delta=sorted(1)-sorted(2);
end
