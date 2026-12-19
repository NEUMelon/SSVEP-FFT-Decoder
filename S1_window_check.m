function scores = S1_window_check(root,out)
% 比较不同时间窗下 Oz 的离线表现，所有窗口都在滤波后截取。
% 默认使用 data 目录，输出至 results。可传入输入、输出目录。
if nargin<1, root=[]; end
if nargin<2, out=[]; end
[root,file,out] = prepare_data(root,out);
D=load(file,'data');
L=load(fullfile(root,'Freq_Phase.mat'),'freqs');
[f,id]=sort(L.freqs(:));
assert(max(abs(f-(8:.2:15.8)'))<1e-7)
[b,a]=butter(4,[5 40]/125,'bandpass');
x=reshape(permute(D.data(62,:,id,:),[2 3 4 1]),1500,[]);
Y=filtfilt(b,a,x);
% 先对整段 6 秒信号双向带通，再截取窗口，故不代表实时可用的时长。
% 35 个样点对应 140 ms。所有窗口限制在闪烁期间，不取额外休息段。
res = [];
for lag=[0 35]
for tw=[.6 1 2 3 4 5]
    N=round(tw*250);
    if N+lag>1250, continue; end
    t=125+lag+(1:N);
    % 短窗补零到 1250 点，在真实候选频率处取值，不改变实际分辨率。
    Z=reshape(fft(Y(t,:),1250,1)*2/N,1250,40,6);
    S=zeros(40,40,6); Bidx=[(41:80)' (81:2:159)'];
    for r=1:6
        for h=1:2
            X=Z(Bidx(:,h),:,setdiff(1:6,r));
            B=median(abs(X),[2,3]);
            P=zeros(40,1);
            for k=1:40
                z=X(k,k,:); P(k)=angle(mean(z./max(abs(z),eps),'all'));
            end
            S(:,:,r)=S(:,:,r)+real(Z(Bidx(:,h),:,r).*exp(-1i*P))./max(B,eps);
        end
    end
    [~,p]=max(S,[],1);
    p=reshape(p,40,6); right=p==(1:40)';
    fp=nnz(~right & ismember(p,[13,14]));
    res(end+1,:)=[lag*4 tw nnz(right) 100*nnz(right)/240 fp sum(right(13,:)) sum(right(14,:))];
end
end
scores=array2table(res,'VariableNames',{'Offset_ms','Window_s','Correct','Accuracy_pct', ...
    'False104or106','Hit104','Hit106'});
writetable(scores,fullfile(out,'windows.csv'));
disp(scores)
end
