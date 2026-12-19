function [sn,sp,s] = predictScores(test,B,P,k,h)
% 仅用待测频谱和训练所得的参考值，不传入待测标签
a = test(k,:); b = test(h,:);
% 将复频谱旋转到参考相位，取实部即 A*cos(当前相位 - 参考相位)。
u = real(a.*exp(-1i*P(:,1)));
v = real(b.*exp(-1i*P(:,2)));
sn = abs(a)./B(:,1)+abs(b)./B(:,2);
sp = u+v;
s = u./B(:,1)+v./B(:,2);
end
