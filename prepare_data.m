function [root,file,out] = prepare_data(root,out)
%PREPARE_DATA Locate S1, unpack the original 7z if necessary, set output path.
base = fileparts(mfilename('fullpath'));
if nargin<1 || isempty(root), root=fullfile(base,'data'); end
if nargin<2 || isempty(out), out=fullfile(base,'results'); end
for name = ["Freq_Phase.mat" "64-channels.loc"]
    assert(isfile(fullfile(root,name)), 'Missing %s in %s.',name,root);
end
file = fullfile(root,'S1.mat');
if ~isfile(file)
    arc = fullfile(root,'S1.mat.7z');
    info = dir(arc);
    assert(~isempty(info),'Missing S1.mat and S1.mat.7z in %s.', root);
    assert(info.bytes>1024, ...
        'S1.mat.7z looks like a Git LFS pointer. Run git lfs pull in the repository.');
    assert(info.bytes==105644644, ...
        'Unexpected S1.mat.7z size. Check the download or extract S1.mat manually.');
    unpackS1(root);
end
if ~isfolder(out), mkdir(out); end
end

function unpackS1(root)
% Keep paths out of shell commands and extract only the required file.
old = pwd;
restore = onCleanup(@()cd(old));
cd(root);
stage = tempname(pwd);
mkdir(stage);
cleanup = onCleanup(@()cleanStage(stage));
cd(stage);
commands = {'bsdtar -xf ../S1.mat.7z S1.mat', ...
            '7zz e -y ../S1.mat.7z S1.mat', ...
            '7z e -y ../S1.mat.7z S1.mat'};
if ispc || ismac
    commands = [{'tar -xf ../S1.mat.7z S1.mat'},commands];
end
for k = 1:numel(commands)
    [status,~] = system(commands{k});
    if status==0 && isfile('S1.mat')
        movefile('S1.mat',fullfile('..','S1.mat'));
        return
    end
end
error('Extract S1.mat.7z manually so that S1.mat sits beside the archive.');
end

function cleanStage(stage)
if strcmp(pwd,stage), cd('..'); end
file = fullfile(stage,'S1.mat');
if isfile(file), delete(file); end
if isfolder(stage), rmdir(stage); end
end
