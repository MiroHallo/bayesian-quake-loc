function h = subaxis(varargin)
% SUBAXIS Create axes in tiled positions (just like subplot but better).
%
% Author: Aslak Grinsted, Miroslav Hallo
%
% Original code: Copyright (C) 2001-2003 Aslak Grinsted
% Refactored code: Copyright (C) 2026 Miroslav Hallo
% This program is published under the GNU General Public License (GNU GPL).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% SETTINGS:
%     Spacing, SpacingHoriz, SpacingVert
%     Padding, PaddingRight, PaddingLeft, PaddingTop, PaddingBottom
%     Margin, MarginRight, MarginLeft, MarginTop, MarginBottom
%     Holdaxis
%     - All units are relative (e.g. from 0 to 1)
%     - Abbreviations of parameters can be used.
%       (e.g. MR instead of MarginRight)
%     - Holdaxis won't delete any axes below
%
% OUTPUT:
% h - axes/subplot object handle
%
% USAGE:
%     h = subaxis(rows, cols, cellno [,settings])
%     h = subaxis(rows, cols, cellx, celly [,settings])
%     h = subaxis(rows, cols, cellx, celly, spanx, spany [,settings])
%
% EXAMPLE:
%     subaxis(2,1,1,'SpacingVert',0,'MR',0); 
%     imagesc(magic(3))
%     subaxis(2,'p',.02);
%     imagesc(magic(4))
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

f = gcf;

% Read settings from appdata
Args = getappdata(f, 'subaxis_args');

if ~(isstruct(Args) && all(isfield(Args, {'SpacingHorizontal', ...
        'SpacingVertical', 'Holdaxis', 'rows', 'cols'})))
    ud = get(f, 'UserData');
    if isstruct(ud) && all(isfield(ud, {'SpacingHorizontal', ...
            'SpacingVertical', 'Holdaxis', 'rows', 'cols'}))
        Args = ud;
    else
        Args = struct( ...
            'Holdaxis',          0, ...
            'SpacingVertical',   0.05, ...
            'SpacingHorizontal', 0.05, ...
            'PaddingLeft',       0, ...
            'PaddingRight',      0, ...
            'PaddingTop',        0, ...
            'PaddingBottom',     0, ...
            'MarginLeft',        0.1, ...
            'MarginRight',       0.1, ...
            'MarginTop',         0.1, ...
            'MarginBottom',      0.1, ...
            'rows',              [], ...
            'cols',              []);
    end
end

% Parse input arguments
Args = parseArgs(varargin, Args, {'Holdaxis'}, ...
    {'Spacing', {'sh', 'sv'}; ...
     'Padding', {'pl', 'pr', 'pt', 'pb'}; ...
     'Margin',  {'ml', 'mr', 'mt', 'mb'}});

if numel(Args.NumericArguments) > 1
    Args.rows = Args.NumericArguments{1};
    Args.cols = Args.NumericArguments{2};
    Args.NumericArguments = Args.NumericArguments(3:end);
end

% Save for next call of subaxis() in the same figure
setappdata(f, 'subaxis_args', Args);

if isempty(Args.rows) || isempty(Args.cols)
    error('subaxis:ArgumentError', 'Number of rows and columns must be specified.');
end

switch numel(Args.NumericArguments)
    case 0
        if nargout > 0
            h = gobjects(0);
        end
        return
    case 1
        cellno = Args.NumericArguments{1};
        x1 = mod(cellno - 1, Args.cols) + 1;
        x2 = x1;
        y1 = floor((cellno - 1) / Args.cols) + 1;
        y2 = y1;
    case 2
        x1 = Args.NumericArguments{1};
        x2 = x1;
        y1 = Args.NumericArguments{2};
        y2 = y1;
    case 4
        x1 = Args.NumericArguments{1};
        x2 = x1 + Args.NumericArguments{3} - 1;
        y1 = Args.NumericArguments{2};
        y2 = y1 + Args.NumericArguments{4} - 1;
    otherwise
        error('subaxis:ArgumentError', 'Invalid number of numeric arguments.');
end

if x1 < 1 || x2 > Args.cols || y1 < 1 || y2 > Args.rows
    error('subaxis:ArgumentError', 'Cell index exceeds grid size.');
end

cellwidth  = ((1 - Args.MarginLeft - Args.MarginRight) - (Args.cols - 1) * Args.SpacingHorizontal) / Args.cols;
cellheight = ((1 - Args.MarginTop - Args.MarginBottom) - (Args.rows - 1) * Args.SpacingVertical) / Args.rows;
xpos1 = Args.MarginLeft + Args.PaddingLeft + cellwidth * (x1 - 1) + Args.SpacingHorizontal * (x1 - 1);
xpos2 = Args.MarginLeft - Args.PaddingRight + cellwidth * x2 + Args.SpacingHorizontal * (x2 - 1);
ypos1 = Args.MarginTop + Args.PaddingTop + cellheight * (y1 - 1) + Args.SpacingVertical * (y1 - 1);
ypos2 = Args.MarginTop - Args.PaddingBottom + cellheight * y2 + Args.SpacingVertical * (y2 - 1);

pos = [xpos1, 1 - ypos2, xpos2 - xpos1, ypos2 - ypos1];

if any(pos(3:4) <= 0)
    error('subaxis:ArgumentError', 'Margins, padding, or spacing are too large for the figure size.');
end

if Args.Holdaxis
    ax = axes('Position', pos, 'Parent', f);
else
    ax = subplot('Position', pos, 'Parent', f);
end
set(ax, 'Box', 'on', 'Units', get(f, 'DefaultAxesUnits'), 'Tag', 'subaxis');

if nargout > 0
    h = ax;
end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function ArgStruct = parseArgs(args, ArgStruct, varargin)
% ARGSTRUCT Helper function for parsing varargin.
%
% Author: Aslak Grinsted, Miroslav Hallo
%
% Original code: Copyright (C) 2003 Aslak Grinsted
% Refactored code: Copyright (C) 2026 Miroslav Hallo
% This program is published under the GNU General Public License (GNU GPL).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% ArgStruct = parseArgs(varargin, ArgStruct [, FlagtypeParams [, Aliases]])
%
% * ArgStruct is the structure full of named arguments with default values.
% * Flagtype params is params that don't require a value (the value will be
%   set to 1 if it is present)
% * Aliases can be used to map one argument-name to several argstruct fields
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Aliases = {};
FlagTypeParams = {};

if ~isempty(varargin)
    FlagTypeParams = lower(cellstr(varargin{1}));
    if numel(varargin) > 1
        Aliases = varargin{2};
    end
end

% Get numeric arguments
NumArgCount = 1;
while (NumArgCount <= numel(args)) && (~ischar(args{NumArgCount}) && ~isstring(args{NumArgCount}))
    NumArgCount = NumArgCount + 1;
end
NumArgCount = NumArgCount - 1;
if NumArgCount > 0
    ArgStruct.NumericArguments = args(1:NumArgCount);
else
    ArgStruct.NumericArguments = {};
end

% Make an accepted fieldname matrix (case insensitive)
Fnames = fieldnames(ArgStruct);
Fnames(strcmp(Fnames, 'NumericArguments')) = [];
Fnames{end, 4} = [];

for i = 1:size(Fnames, 1)
    name = lower(Fnames{i, 1});
    Fnames{i, 2} = name;  % col2 = lower
    Fnames{i, 3} = name(Fnames{i, 1} ~= name);  % col3 = abbreviation letters
    Fnames{i, 4} = ~any(strcmp(Fnames{i, 2}, FlagTypeParams));  % Have a value?
end
FnamesFull = Fnames(:, 2);
FnamesAbbr = Fnames(:, 3);

if ~isempty(Aliases)
    Aliases{end, 3} = [];
    for i = 1:size(Aliases, 1)
        name = lower(Aliases{i, 1});
        FieldIdx = find(strcmp(name, FnamesAbbr));  % Try abbreviations (must be exact)
        if isempty(FieldIdx)
            FieldIdx = find(startsWith(FnamesFull, name));
        end
        Aliases{i, 2} = FieldIdx;
        Aliases{i, 3} = name(Aliases{i, 1} ~= name);
        Aliases{i, 1} = name;
    end
    % Append aliases to the end of FnamesFull and FnamesAbbr
    FnamesFull = [FnamesFull; Aliases(:, 1)];
    FnamesAbbr = [FnamesAbbr; Aliases(:, 3)];
end

% Get parameters
l = NumArgCount + 1;
while l <= numel(args)
    a = args{l};
    if ischar(a) || isstring(a)
        a = lower(char(a));
        FieldIdx = find(strcmp(a, FnamesAbbr));  % Try abbreviations (must be exact)
        if isempty(FieldIdx)
            FieldIdx = find(startsWith(FnamesFull, a));
        end
        if numel(FieldIdx) > 1  % Shortest fieldname should win
            [~, mxi] = min(cellfun(@numel, FnamesFull(FieldIdx)));
            FieldIdx = FieldIdx(mxi);
        end
        if FieldIdx > size(Fnames, 1)  % It's an alias type
            FieldIdx = Aliases{FieldIdx - size(Fnames, 1), 2};
        end

        if isempty(FieldIdx)
            error('subaxis:UnknownParameter', 'Unknown named parameter: %s', a);
        end
        for curField = FieldIdx(:)'  % If it is an alias it could be more than one
            if Fnames{curField, 4}
                if l + 1 > numel(args)
                    error('subaxis:MissingValue', 'Missing value for parameter: %s', a);
                end
                val = args{l + 1};
            else
                val = 1;  % Parameter is of flag type and is set (1 = true)
            end
            ArgStruct.(Fnames{curField, 1}) = val;
        end
        l = l + 1 + Fnames{FieldIdx(1), 4};
    else
        error('subaxis:ExpectedParameter', 'Expected a named parameter.');
    end
end

end
