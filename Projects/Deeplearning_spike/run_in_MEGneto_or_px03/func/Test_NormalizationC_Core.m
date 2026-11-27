function Test_NormalizationC_Core
% Core numerical checks; runnable in MATLAB or GNU Octave (no toolboxes).
rng(4); v=randn(1,6000);
X=[v;3*v;10*v;30*v]; types={'mag';'mag';'grad';'grad'};
o=struct('minimumCleanSamples',1000);
s=SpikeScout_NormalizationC('fit',X,types,o);
unit=1.482602218505602*median(abs(v-median(v)));
assert(abs(s.scaleMag-2*unit)<1e-12);
assert(abs(s.scaleGrad-20*unit)<1e-12);
assert(isscalar(s) && numel(s.channelTypes)==4);
E=X(:,101:251)+[100;200;300;400];
Y=SpikeScout_NormalizationC('apply',E,s);
expected=bsxfun(@rdivide,bsxfun(@minus,E,median(E,2)), ...
    [s.scaleMag;s.scaleMag;s.scaleGrad;s.scaleGrad]);
assert(max(abs(double(Y(:))-expected(:)))<1e-6);
assert(max(abs(median(double(Y),2)))<1e-6);
% Within-type amplitude ratios survive: channels are not individually scaled.
assert(abs(std(double(Y(2,:)))/std(double(Y(1,:)))-3)<1e-6);
assert(abs(std(double(Y(4,:)))/std(double(Y(3,:)))-3)<1e-6);
% New run gets its OWN scales; a common run gain cancels consistently.
s2=SpikeScout_NormalizationC('fit',7*X,types,o);
Y2=SpikeScout_NormalizationC('apply',7*E,s2);
assert(max(abs(double(Y(:))-double(Y2(:))))<1e-6);
% Explicit artifact exclusion removes its influence on scale estimation.
Z=[X 1e8*ones(4,2000)]; q=o; q.goodSamples=[true(1,6000) false(1,2000)];
sq=SpikeScout_NormalizationC('fit',Z,types,q);
assert(abs(sq.scaleMag-s.scaleMag)<1e-12 && abs(sq.scaleGrad-s.scaleGrad)<1e-12);
% Bad channels do not affect scale estimation and are zeroed after centering.
q=o; q.badChannelMask=[false;true;false;false];
sb=SpikeScout_NormalizationC('fit',X,types,q);
assert(abs(sb.scaleMag-unit)<1e-12);
Yb=SpikeScout_NormalizationC('apply',E,sb); assert(all(Yb(2,:)==0));
% Clipping is optional and disabled by default.
assert(isinf(s.clipLimit)); sc=s; sc.clipLimit=0.5;
[Yc,ci]=SpikeScout_NormalizationC('apply',E,sc);
assert(max(abs(Yc(:)))<=0.5 && ci.nClipped>0);
expect_error(@() SpikeScout_NormalizationC('fit',zeros(4,6000),types,o),'NormalizationC:Scale');
expect_error(@() SpikeScout_NormalizationC('fit',X,{'mag';'mag';'mag';'mag'},o),'NormalizationC:Scale');
expect_error(@() SpikeScout_NormalizationC('fit',X,{'x';'mag';'grad';'grad'},o),'NormalizationC:Types');
expect_error(@() SpikeScout_NormalizationC('apply',E(1:3,:),s),'NormalizationC:Channels');
Q=E; Q(1,1)=NaN;
expect_error(@() SpikeScout_NormalizationC('apply',Q,s),'NormalizationC:Nonfinite');
fprintf('PASS: Normalization C shared scales, topography ratios, run gain, QC masks, bad channels, clipping, and failure guards.\n');
% Omitted patients are added only through explicit assignments; reference
% validation/test membership stays identical, including run-alias checks.
reference={{'Alpha_One_Run01_raw'};{'beta_one'};{'gamma_one'}};
extra={'delta_one','train';'epsilon_one','train';'zeta_one','train';'eta_one','train'};
[locked,audit]=SpikeScout_Resolve_Patient_Splits_C(reference,extra);
assert(isequal(locked{1},{'alpha_one';'delta_one';'epsilon_one';'zeta_one';'eta_one'}));
assert(isequal(locked{2},{'beta_one'}) && isequal(locked{3},{'gamma_one'}));
assert(sum(strcmp(audit.AssignmentSource,'explicit_addition'))==4);
[unchanged,~]=SpikeScout_Resolve_Patient_Splits_C(reference);
assert(numel(unchanged{1})==1); % default never silently adds anybody
expect_error(@() SpikeScout_Resolve_Patient_Splits_C(reference, ...
    {'ALPHA_ONE_Run02_raw','test'}),'NormalizationC:ExistingAssignment');
expect_error(@() SpikeScout_Resolve_Patient_Splits_C(reference, ...
    {'delta_one_run01','train';'DELTA_ONE_Run02_raw','test'}),'NormalizationC:DuplicateAssignment');
expect_error(@() SpikeScout_Resolve_Patient_Splits_C(reference, ...
    {'delta_one','training'}),'NormalizationC:InvalidSplit');
leaked=reference; leaked{2}={'ALPHA_ONE_Run02_raw'};
expect_error(@() SpikeScout_Resolve_Patient_Splits_C(leaked,extra),'NormalizationC:Leakage');
fprintf('PASS: four explicit training additions preserve validation/test membership and reject reassignment, duplicate aliases, and invalid roles.\n');
end
function expect_error(fn,id)
got=false;
try, fn(); catch ex, got=strcmp(ex.identifier,id); end
assert(got,['Expected error: ' id]);
end
