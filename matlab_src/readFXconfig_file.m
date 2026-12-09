function outputStruct = readFXconfig_file(path)
%reads and return the content of a config file generated in FX measurement
%in the MeBioS Labview FX setup (xml file)
%
% outputStruct = readFXconfig_file(path)
%
% 'path' can be a direct path to the xml file or can be the containing
% folder

outputStruct = struct;

if ~isfile(path)
    D = dir(fullfile(path,'*.xml'));
    if isempty(D) || numel(D) > 1
        warning('no unique xml file found at specified location, (if any)')
    end

    try
        path = fullfile(D.folder,D.name);
    catch
        outputStruct = struct;
        return;
    end

end
docNode = xmlread(path);
clusterNode = docNode.getElementsByTagName('Cluster').item(0);

%%
types = {'String','U32','Boolean'};
for j = 1:numel(types)
    Nodes = clusterNode.getElementsByTagName(types{j});
    for i = 1:Nodes.getLength
        Node = Nodes.item(i-1);
        name = char(Node.getElementsByTagName('Name').item(0).getFirstChild.getData);
        name = strrep(name,' ','_');
        
        switch types{j}
            case 'String'
                val = char(Node.getElementsByTagName('Val').item(0).getFirstChild.getData);
            case {'U32','Boolean'}
                val = str2double(char(Node.getElementsByTagName('Val').item(0).getFirstChild.getData));
           

        end
        
        outputStruct.(name) = val;
    end
end