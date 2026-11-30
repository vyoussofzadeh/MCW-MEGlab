function Test_Notch60_C
% MATLAB Signal Processing Toolbox, or Octave with pkg load signal.
rng(24); Fs=200; t=(0:11999)/Fs; n=numel(t);
gain=[1e-13;2e-13;1e-11;2e-11]; types={'mag';'mag';'grad';'grad'};
base=randn(4,n)+repmat(2*sin(2*pi*8*t),4,1);
amp=10+30*t/t(end);
X=bsxfun(@times,base+repmat(amp.*sin(2*pi*60*t),4,1),gain);
[Y,spec]=SpikeScout_Notch60_C(X,Fs);
good=t>=5 & t<=55;
Q=SpikeScout_LineNoise_QC(X,Y,Fs,types,good);
assert(all(Q.ChannelReduction_dB>20));
[~,i8]=min(abs(Q.FrequencyHz-8));
assert(max(abs(Q.PSDAfter(:,i8)./Q.PSDBefore(:,i8)-1))<0.01);
assert(isequal(size(Y),size(X)) && all(isfinite(Y(:))));
assert(isequal(spec.bandHz,[59 61]) && spec.butterDesignOrder==2 && ~spec.productionDefault);
% Filter coefficients and physical-unit scaling behave independently of gain.
Y2=SpikeScout_Notch60_C(10*X,Fs);
assert(max(abs(Y2(:)-10*Y(:)))/max(abs(Y2(:)))<1e-9);
% Known bad channels can contain nonfinite values and are explicitly zeroed.
Z=X; Z(2,:)=NaN; bad=[false;true;false;false];
Yb=SpikeScout_Notch60_C(Z,Fs,bad);
assert(all(Yb(2,:)==0) && all(isfinite(Yb(:))));
got=false; try, SpikeScout_Notch60_C(Z,Fs); catch ex, got=strcmp(ex.identifier,'Notch60C:Nonfinite'); end
assert(got);
fprintf('PASS: candidate notch suppresses time-varying 60 Hz, preserves the 8 Hz control, and handles SI units and known bad channels.\n');
end
