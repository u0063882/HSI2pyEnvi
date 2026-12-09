function [measurements, unmatchedRefs] = matchFXReferences(rootFolder,options)
%MATCHFXREFERENCES Inventory FX measurements and their XML-matched refs.
%   [T, unused] = matchFXReferences("D:\MOBA\dataset\FX10")
%   T has one row per measurement. T.DarkRefs{k} and T.WhiteRefs{k}
%   contain all matching names for row k. Nested reference names are
%   relative to rootFolder. A nested reference is eligible for its own
%   measurement only. A reference directly under rootFolder is shared.
%   Both reference types require an exact exposure and gain match.
%   TakeClosestRefInTime=true selects one compatible reference per type
%   using the smallest absolute XML file creation-time difference.
%   Ties are resolved alphabetically. Unused references are returned.
%   excludeRefs=["test","old"] excludes references whose folder names
%   contain either substring, ignoring case. Excluded names are returned
%   in unmatchedRefs.
%   excludeMeasurements=["test","old"] omits matching measurement folders.
%   Their local references are included in unmatchedRefs.
%   MeasurementFolders specifies root-relative folders to match, including
%   WhiteRef folders when they are the captures being dark-corrected.
arguments
    rootFolder (1,1) string
    options.MeasurementFolders string = strings(0,1)
    options.TakeClosestRefInTime (1,1) logical = false
    options.excludeRefs string = strings(0,1)
    options.excludeMeasurements string = strings(0,1)
end
assert(isfolder(rootFolder), 'Folder does not exist: %s', rootFolder);

numericFields = ["Width","Height","OffsetX","OffsetY","BinningHorizontal", ...
    "BinningVertical","ExposureTime","Gain"];
children = subfolderNames(rootFolder);
rootRefs = isReference(children);
sampleNames = children(~rootRefs & ~strcmpi(children,"ENVI"));
if ~isempty(options.MeasurementFolders)
    sampleNames = unique(options.MeasurementFolders(:),'stable');
    assert(all(strlength(sampleNames) > 0 & isfolder(fullfile(rootFolder,sampleNames))), ...
        'Each MeasurementFolders entry must name a folder under rootFolder.');
    rootRefs = rootRefs & ~ismember(children,sampleNames);
end
refNames = children(rootRefs);
refOwner = strings(numel(refNames),1);
refLeaf = refNames;
for k = 1:numel(sampleNames)
    childNames = subfolderNames(fullfile(rootFolder,sampleNames(k)));
    localRefs = childNames(isReference(childNames));
    localRefs = localRefs(~ismember(fullfile(sampleNames(k),localRefs),sampleNames));
    if isempty(localRefs), continue; end
    refLeaf = [refLeaf; localRefs]; %#ok<AGROW>
    refNames = [refNames; fullfile(sampleNames(k),localRefs)]; %#ok<AGROW>
    refOwner = [refOwner; repmat(sampleNames(k),numel(localRefs),1)]; %#ok<AGROW>
end

fprintf('Found %d measurement folders and %d reference folders.\n', ...
    numel(sampleNames),numel(refNames));
totalRefs = numel(refNames);
skipSamples = matchesExclusion(sampleNames,options.excludeMeasurements);
excludedOwners = sampleNames(skipSamples);
sampleNames = sampleNames(~skipSamples);
if any(skipSamples)
    fprintf('Excluded %d measurement folders by name.\n',nnz(skipSamples));
end

skipRefs = matchesExclusion(refLeaf,options.excludeRefs) | ismember(refOwner,excludedOwners);
excludedRefs = refNames(skipRefs);
refNames = refNames(~skipRefs);
refOwner = refOwner(~skipRefs);
refLeaf = refLeaf(~skipRefs);
if any(skipRefs)
    fprintf('Excluded %d reference folders by name or measurement ownership.\n',nnz(skipRefs));
end

fprintf('Reading reference XML files...\n');
[refModel, refValues, refStatus, refCreated] = readConfigs( ...
    rootFolder,refNames,numericFields,options.TakeClosestRefInTime);
fprintf('Reading measurement XML files...\n');
[sampleModel, sampleValues, sampleStatus, sampleCreated] = readConfigs( ...
    rootFolder,sampleNames,numericFields,options.TakeClosestRefInTime);
isDark = startsWith(refLeaf,"DarkRef",'IgnoreCase',true);
isWhite = startsWith(refLeaf,"WhiteRef",'IgnoreCase',true);
validRef = refStatus == "OK";
used = false(numel(refNames),1);
darkMatches = cell(numel(sampleNames),1);
whiteMatches = cell(numel(sampleNames),1);

fprintf('Matching references...\n');
for k = 1:numel(sampleNames)
    matching = false(numel(refNames),1);
    if sampleStatus(k) == "OK"
        eligible = validRef & (refOwner == "" | refOwner == sampleNames(k));
        matching = eligible & strcmpi(refModel,sampleModel(k)) & ...
            all(refValues == sampleValues(k,:),2);
    end
    dark = find(matching & isDark);
    white = find(matching & isWhite);
    if options.TakeClosestRefInTime
        dark = closestReference(dark,refNames,refCreated,sampleCreated(k));
        white = closestReference(white,refNames,refCreated,sampleCreated(k));
    end
    darkMatches{k} = sort(refNames(dark));
    whiteMatches{k} = sort(refNames(white));
    used([dark;white]) = true;
    fprintf('  [%d/%d] %s | dark %d | white %d | %s\n', ...
        k,numel(sampleNames),sampleNames(k),numel(darkMatches{k}), ...
        numel(whiteMatches{k}),sampleStatus(k));
end

measurements = table(sampleNames,darkMatches,whiteMatches,sampleModel, ...
    'VariableNames',{'Measurement','DarkRefs','WhiteRefs','Model_Name'});
measurements = [measurements, array2table(sampleValues,'VariableNames',cellstr(numericFields))];
measurements.XMLStatus = sampleStatus;
unmatchedRefs = sort([refNames(~used); excludedRefs]);
fprintf('Done. %d of %d reference folders matched at least one measurement. %d unmatched.\n', ...
    nnz(used),totalRefs,numel(unmatchedRefs));

for k = find(~validRef).'
    warning('MOBA:ReferenceXML','%s: %s',refNames(k),refStatus(k));
end
end

function excluded = matchesExclusion(names,patterns)
patterns = strip(patterns(:));
patterns = patterns(~ismissing(patterns));
patterns = patterns(strlength(patterns) > 0);
excluded = false(size(names));
if ~isempty(patterns)
    excluded = contains(names,patterns,'IgnoreCase',true);
end
end

function names = subfolderNames(parent)
entries = dir(parent);
names = reshape(string({entries([entries.isdir]).name}),[],1);
names = sort(names(~ismember(names,[".",".."])));
end

function match = isReference(names)
match = startsWith(names,"DarkRef",'IgnoreCase',true) | ...
    startsWith(names,"WhiteRef",'IgnoreCase',true);
end

function selected = closestReference(candidates,names,created,sampleTime)
    candidates = candidates(isfinite(created(candidates)));
    if isempty(candidates) || ~isfinite(sampleTime)
        selected = zeros(0,1);
        return
    end
    [~,order] = sort(names(candidates));
    candidates = candidates(order);
    [~,first] = min(abs(created(candidates)-sampleTime));
    selected = candidates(first);
end

function [models, values, statuses, created] = readConfigs(root,names,numericFields,readCreationTime)
models = strings(numel(names),1);
values = nan(numel(names),numel(numericFields));
statuses = repmat("OK",numel(names),1);
created = nan(numel(names),1);
for k = 1:numel(names)
    try
        folder = fullfile(root,names(k));
        xml = findCameraXML(folder);
        [models(k),values(k,:)] = readCameraXML(xml,numericFields);
    catch err
        statuses(k) = string(err.message);
    end
    if readCreationTime && statuses(k) == "OK"
        try
            xmlFile = java.io.File(char(xml));
            attributes = javaMethod('readAttributes','java.nio.file.Files', ...
                xmlFile.toPath(),'basic:creationTime',javaArray('java.nio.file.LinkOption',0));
            creationTime = attributes.get('creationTime');
            milliseconds = double(creationTime.toMillis());
            assert(milliseconds > 0,'Creation timestamp is unavailable.');
            created(k) = milliseconds;
        catch err
            statuses(k) = "XML creation time unavailable: " + string(err.message);
        end
    end
    if mod(k,25) == 0 || k == numel(names)
        fprintf('  Read %d/%d XML configurations.\n',k,numel(names));
    end
end
end

function xml = findCameraXML(folder)
[parent,leaf] = fileparts(folder);
xml = fullfile(folder,leaf + ".xml");
if isfile(xml), return; end

entries = dir(folder);
entries = entries(~[entries.isdir] & endsWith({entries.name},'.xml','IgnoreCase',true));
if isscalar(entries)
    xml = fullfile(folder,entries.name);
    return
end

xml = fullfile(parent,leaf + ".xml");
if isfile(xml), return; end
assert(isempty(entries), 'Multiple XML files in %s with no same-named configuration.',folder);
error('MOBA:MissingXML','No acquisition XML found for %s.',folder);
end

function [model, values] = readCameraXML(xml,numericFields)
% The LabVIEW reader handles standard FX files with a single camera cluster.
% Keep the legacy reader for other layouts and its original error messages.
xmlText = fileread(char(xml));
clusterTags = regexp(xmlText,'<Cluster(?:\s[^>]*)?>','match');
cameraCluster = regexp(xmlText, ...
    '<Cluster(?:\s[^>]*)?>\s*<Name>\s*CameraParameters\s*</Name>', ...
    'once','ignorecase');
if isscalar(clusterTags) && ~isempty(cameraCluster)
    try
        config = readFXconfig_file(char(xml));
        model = strip(string(config.Model_Name));
        values = nan(1,numel(numericFields));
        for j = 1:numel(numericFields)
            value = config.(numericFields(j));
            if isnumeric(value)
                values(j) = value;
            else
                values(j) = str2double(string(value));
            end
        end
        if isscalar(model) && ~ismissing(model) && strlength(model) > 0 && ...
                isreal(values) && all(isfinite(values))
            return
        end
    catch
        % The legacy reader handles unsupported field types and diagnostics.
    end
end
[model,values] = readLegacyCameraXML(xml,numericFields);
end

function [model, values] = readLegacyCameraXML(xml,numericFields)
doc = xmlread(char(xml));
clusters = doc.getElementsByTagName('Cluster');
fields = ["Model_Name",numericFields];
for k = 0:clusters.getLength()-1
    cluster = clusters.item(k);
    node = cluster.getFirstChild();
    clusterName = "";
    config = strings(size(fields));
    while ~isempty(node)
        if node.getNodeType() == 1
            if strcmp(char(node.getNodeName()),'Name')
                clusterName = strtrim(string(char(node.getTextContent())));
            else
                names = node.getElementsByTagName('Name');
                vals = node.getElementsByTagName('Val');
                if names.getLength() == 1 && vals.getLength() == 1
                    name = strtrim(string(char(names.item(0).getTextContent())));
                    idx = fields == name;
                    if any(idx)
                        config(idx) = strtrim(string(char(vals.item(0).getTextContent())));
                    end
                end
            end
        end
        node = node.getNextSibling();
    end
    if strcmpi(clusterName,"CameraParameters")
        assert(all(strlength(config) > 0),'Missing settings in %s: %s.', ...
            xml,strjoin(fields(config == ""),', '));
        model = config(1);
        values = str2double(config(2:end));
        assert(isreal(values) && all(isfinite(values)), 'Invalid numeric settings in %s.',xml);
        return
    end
end
error('MOBA:MissingCameraParameters','No CameraParameters cluster found in %s.',xml);
end
