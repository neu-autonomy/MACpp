function [ph,msg] = shadedErrorBar(x,y,errBar,varargin)
%shadedErrorBar Plot a line with a shaded error bar.
%
%   [ph,msg] = shadedErrorBar(x,y,errBar, ...)
%
%   Plots a line with a shaded error bar.
%
%   Inputs:
%       x       - x-values for the line (vector)
%       y       - y-values for the line (vector)
%       errBar  - error bar values (vector or 2xN matrix)
%                 If vector, assumes symmetric error bars.
%                 If 2xN matrix, errBar(1,:) are lower bounds, errBar(2,:) are upper bounds.
%       ...     - optional arguments passed to plot() for the line,
%                 and to patch() for the shaded area.
%
%   Outputs:
%       ph      - handle to the plot objects (line and patch)
%       msg     - message indicating any issues
%
%   Example:
%       x = 1:10;
%       y = sin(x);
%       errBar = rand(1,10)*0.5;
%       shadedErrorBar(x,y,errBar,'-r','patchSaturation',0.2);
%
%   Based on shadedErrorBar by Rob Campbell, 2009.
%   Modified by Alan, 2025.

msg = [];
ph = [];

if nargin < 3
    error('Too few arguments');
end

if size(errBar,1) == 1 || size(errBar,1) == 2
    % This is good
else
    fprintf('errBar input must be a vector or a 2xN matrix; not displaying error bar\n');
end

if size(errBar,1) == 1
    errBar = repmat(errBar,2,1);
end

% Check for patchSaturation
patchSaturation = 0.2; % Default
if any(strcmpi(varargin,'patchSaturation'))
    ind = find(strcmpi(varargin,'patchSaturation'));
    patchSaturation = varargin{ind+1};
    varargin([ind,ind+1]) = []; % Remove from varargin
end

% Plot the line
ph(1) = plot(x,y,varargin{:});
hold on;

% Plot the shaded area
yP = [y + errBar(1,:), fliplr(y - errBar(2,:))];
xP = [x, fliplr(x)];

% Get line color
lineColor = get(ph(1),'Color');
faceColor = lineColor;
edgeColor = 'none';
alpha = patchSaturation;


% Remove NaN-contaminated parts by splitting into segments
finiteMask = ~isnan(xP) & ~isnan(yP);
dBreaks = diff([0 finiteMask 0]);  % look for transitions
startIdx = find(dBreaks == 1);
endIdx   = find(dBreaks == -1) - 1;

for k = 1:numel(startIdx)
    idx = startIdx(k):endIdx(k);
    ph(2) = patch(xP(idx), yP(idx), 1, ...
        'FaceColor', faceColor, ...
        'EdgeColor', edgeColor, ...
        'FaceAlpha', alpha, ...
        'HandleVisibility', 'off');
end
% ph(2) = patch(xP,yP,1,'FaceColor',faceColor,'EdgeColor',edgeColor,'FaceAlpha',alpha, 'HandleVisibility', 'off');

uistack(ph(1),'top'); % Bring line to front

end