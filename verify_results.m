function R = verify_results()
%VERIFY_RESULTS Reproduce the S1 experiment from data/ and compare predictions.
% Run from the repository root with MATLAB and Signal Processing Toolbox.
R = DSP_SSVEP();
[A,checks] = audit_Oz();
T = audit_ablation();
W = S1_window_check();
assert(isequal(R.cv.metrics.Correct(:)',[102 145 200 214 192 226]), ...
    'Unexpected Oz totals across scoring rules.');
assert(isequal(R.cv.byBlock(6,:),[37 39 40 37 35 38]), ...
    'Unexpected number of correct predictions by block.');
hz = @(i) round(8+0.2*(i(:)-1),1);
assert(isequal(A.Block,repelem((1:6)',40)) && ...
    all(abs(A.TargetHz-hz(repmat((1:40)',6,1)))<1e-7));
assert(all(abs(A.PredHz-hz(R.cv.pred(:,:,6)))<1e-7), ...
    'FFT predictions differ from the independent DFT implementation.');
assert(isequal(A.Block,T.Block) && all(abs(T.TargetHz-A.TargetHz)<1e-7));
assert(all(abs(T.Full-A.PredHz)<1e-7) && ...
    all(abs(T.NoPhase-hz(R.cv.pred(:,:,4)))<1e-7) && ...
    all(abs(T.NoNorm-hz(R.cv.pred(:,:,5)))<1e-7));
assert(isequal(sum(T{:,7:10},1),[192 192 214 226]));
assert(nnz(~T.HitNoHarmonic & ~T.HitNoNorm)==28);
assert(checks.cropFirst==224 && checks.forward==110 && ...
    nnz(R.cv.forward==(1:40)')==checks.forward);
assert(mean(checks.permutationHits)/240<0.05, ...
    'Unexpectedly high performance after label permutation.');
assert(isequal(W.Correct(W.Offset_ms==0 & W.Window_s>=1)',[91 150 191 220 226]));
assert(nnz(R.byChannel.GainCount>0)==63 && ...
    R.byChannel.Channel(R.byChannel.GainCount<0)=="Cz");
% Sensitivity tests use the same fold definitions as the main experiment.
L = audit_limits();
assert(isequal(L.pred,R.cv.pred(:,:,6)));
assert(isequal(L.timing{:,:}, ...
    [5 0 226 226 214;5 4 213 224 214;5 8 156 225 214;5 12 66 223 215; ...
     4 0 220 220 197;4 4 208 220 198;4 8 146 220 197;4 12 54 220 196]));
assert(isequal(L.window.FilterWhole,W.Correct(W.Offset_ms==0 & W.Window_s>=1)));
assert(isequal(L.window.FilterCrop',[91 150 194 220 224]));
assert(isequal(L.calibration.Splits',[30 60 60 30 6]));
assert(isequal(round(L.calibration.MeanPct',2),[86.92 90.67 92.67 93.42 94.17]));
assert(isequal(L.chronological.HitsOf120',[94 108 110]));
assert(isequal(L.target.HitsOf6([13 14 15])',[6 3 2]));
fprintf('PASS   Timing offsets, window length, calibration and per-target counts\n');
% The post-presentation study is separate from the original single-trial API.
[F,J,Q] = phase_alignment_check();
assert(isequal(F.Shift_ms',-16:4:16) && height(Q)==9*240);
assert(isequal(F.Original(F.Shift_ms>=0 & F.Shift_ms<=12),L.timing{1:4,3}));
assert(isequal(F.Amp(F.Shift_ms>=0 & F.Shift_ms<=12),L.timing{1:4,5}));
assert(isequal(F.Single',[209 217 217 217 218 220 219 216 198]));
assert(isequal(F.Shared',[215 224 225 226 226 226 226 225 215]));
assert(isequal(F.Adaptive',[215 224 225 226 225 225 226 225 215]));
assert(all(abs(Q.OriginalHz(Q.Shift_ms==0)-A.PredHz)<1e-7));
assert(isequal(Q.UseShared,Q.Ratio>=Q.Cutoff));
expect=Q.SingleHz;
expect(logical(Q.UseShared))=Q.SharedHz(logical(Q.UseShared));
assert(isequal(Q.AdaptiveHz,expect));
for k=1:height(F)
    q=Q(Q.Shift_ms==F.Shift_ms(k),:);
    assert(isequal(sum(q{:,4:9}==q.TrueHz,1),F{k,2:7}));
end
assert(height(J)==300 && isequal(J.MaxJitter_ms,repelem([4;8;12],100)));
assert(isequal(sum(reshape(J.Adaptive,100,3)),[21799 21789 21763]));
assert(all(J.UseShared(J.MaxJitter_ms>=8)==0));
fprintf('PASS   Phase compensation, 2160 trial predictions and 300 jitter runs\n');
% Give the single-trial API a raw waveform and the held-out fold's references.
base = fileparts(mfilename('fullpath'));
D = load(fullfile(base,'data','S1.mat'),'data');
for n = 1:height(A)
    r = A.Block(n);
    x = D.data(62,:,A.TargetID(n),r);
    winner = decode_trial(x,R.cv.B(:,:,r),R.cv.P(:,:,r));
    assert(abs(winner-A.PredHz(n))<1e-7,'Unexpected prediction on trial %d.',n);
end
fprintf('\nPASS   Oz 226/240 (94.17%%) | FFT vs DFT 240/240 identical | 64 channels checked\n');
end
