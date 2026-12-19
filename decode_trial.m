function [winner,ranking] = decode_trial(x,B,P)
%DECODE_TRIAL Score one raw, stimulus-aligned 6 s Oz recording at 250 Hz.
%   [hz,ranked] = decode_trial(x,R.cv.B(:,:,r),R.cv.P(:,:,r))
%   B and P are the amplitude medians and reference phases calibrated
%   without block r. Rows follow 8:0.2:15.8 Hz, columns are f and 2f.
%   P is in radians. No target label is required.
validateattributes(x,{'numeric'},{'real','vector','finite','numel',1500});
validateattributes(B,{'numeric'},{'real','finite','positive','size',[40 2]});
validateattributes(P,{'numeric'},{'real','finite','size',[40 2]});
[b,a] = butter(4,[5 40]/125,'bandpass');
y = filtfilt(b,a,double(x(:)));
Z = fft(y(126:1375))/625;
k = (41:80)'; h = 2*k-1;
[normalized,~,score] = predictScores(Z,B,P,k,h);
hz = (8:0.2:15.8)';
[~,best] = max(score);
winner = hz(best);
if nargout>1
    ranking = table(hz,abs(Z(k)),abs(Z(h)),normalized,score, ...
        'VariableNames',{'Hz','Fund_uV','Harmonic_uV','Normalized','Score'});
    ranking = sortrows(ranking,'Score','descend');
end
end
