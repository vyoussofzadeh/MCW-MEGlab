function R = run_Step14j_Pooled_Transient_Event_CV_C(datasetFile, outDir, folds, in)
% Five-fold CV on groups of overlapping event windows from the pooled cohort.
% Events from a patient may occur in both training and test. All overlapping
% waveform windows within a recording stay in the same fold.
%   R = run_Step14j_Pooled_Transient_Event_CV_C;              % preview
%   R = run_Step14j_Pooled_Transient_Event_CV_C([],[],1);      % one fold
%   R = run_Step14j_Pooled_Transient_Event_CV_C([],[],1:5);    % run/resume
if nargin < 1, datasetFile = []; end
if nargin < 2, outDir = []; end
if nargin < 3, folds = []; end
if nargin < 4, in = struct(); end
R = run_Step14i_Pooled_Transient_Subject_CV_C(datasetFile, outDir, folds, in, "event");
end
