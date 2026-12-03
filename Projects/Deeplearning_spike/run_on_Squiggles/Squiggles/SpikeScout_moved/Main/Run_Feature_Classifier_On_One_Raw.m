function outMat = Run_Feature_Classifier_On_One_Raw(rawFile, modelFile, outDir, optsIn)
%% Run_Feature_Classifier_On_One_Raw
% Explicit launcher entry point for a deployed SpikeScout feature model.

if nargin < 1, rawFile = ''; end
if nargin < 2, modelFile = ''; end
if nargin < 3, outDir = ''; end
if nargin < 4 || isempty(optsIn), optsIn = struct(); end

if ~isempty(modelFile)
    info = whos('-file', modelFile);
    if ~ismember('featureModel', {info.name})
        error(['Selected MAT is not a SpikeScout feature-classifier model. ' ...
            'Expected a top-level featureModel variable:\n%s'], modelFile);
    end
end

optsIn.detectorMode = 'feature';
outMat = Run_Model_On_One_Raw(rawFile, modelFile, outDir, optsIn);
end
