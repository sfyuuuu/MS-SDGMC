function [views, truth] = load_benchmark(file)
%LOAD_BENCHMARK Read a MAT file and arrange each view with samples in columns.
if ~isfile(file)
    error('MS_SDGMC:MissingDataset', 'Dataset file not found: %s', file);
end
data = load(file);
viewFields = {'X', 'data', 'fea'};
labelFields = {'truelabel', 'Y', 'gnd', 'gt', 'label', 'labels'};
viewField = find(isfield(data, viewFields), 1);
labelField = find(isfield(data, labelFields), 1);
if isempty(viewField) || isempty(labelField)
    error('MS_SDGMC:MissingFields', 'Feature views or labels are missing in %s.', file);
end
views = data.(viewFields{viewField});
truth = data.(labelFields{labelField});
if iscell(truth)
    truth = truth{1};
end
validateattributes(truth, {'numeric', 'logical'}, {'vector', 'real', 'finite', 'nonempty'});
truth = truth(:);
if ~iscell(views)
    views = {views};
end
n = numel(truth);
if n < 4 || isempty(views)
    error('MS_SDGMC:InvalidDataset', 'Expected at least four samples and one view in %s.', file);
end
for v = 1:numel(views)
    view = views{v};
    validateattributes(view, {'numeric', 'logical'}, {'2d', 'real', 'finite', 'nonempty'});
    if size(view, 1) == n && size(view, 2) ~= n
        view = view.';
    end
    if size(view, 2) ~= n
        error('MS_SDGMC:SampleCountMismatch', 'View %d in %s must contain %d samples.', v, file, n);
    end
    views{v} = double(view);
end
end
