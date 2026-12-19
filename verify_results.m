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
