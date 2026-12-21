function varargout = eigs(varargin)
% EIGS  Octave shim: translate MATLAB (R2017b+) eigenvalue selectors to
%   Octave's and call Octave's own eigs, which the Docker build copies to
%   octave_eigs.m.
%   'largestabs' -> 'lm', 'largestreal' -> 'la', 'smallestreal' -> 'sa',
%   'bothendsreal' -> 'be'.
%   'smallestabs' -> numeric shift -1e-8 (Octave's 'sm' factorizes A itself,
%   which fails for a singular graph Laplacian; for the PSD matrices used here
%   the closest eigenvalues to -1e-8 are the smallest ones), and the result is
%   sorted by ascending magnitude as MATLAB returns it (Octave returns it in
%   descending order, so column 2 would be the wrong eigenpair).
  names = {'largestabs', 'lm'; 'largestreal', 'la'; ...
           'smallestreal', 'sa'; 'bothendsreal', 'be'};
  smallest = false;
  for a = 2:numel(varargin)
    if ischar(varargin{a})
      if strcmpi(varargin{a}, 'smallestabs')
        varargin{a} = -1e-8;
        smallest = true;
        continue;
      end
      hit = strcmpi(varargin{a}, names(:, 1));
      if any(hit)
        varargin{a} = names{hit, 2};
      end
    end
  end
  nout = max(nargout, 1);
  [varargout{1:nout}] = octave_eigs(varargin{:});
  if smallest
    if nout == 1
      [~, idx] = sort(abs(varargout{1}), 'ascend');
      varargout{1} = varargout{1}(idx);
    else
      d = diag(varargout{2});
      [~, idx] = sort(abs(d), 'ascend');
      varargout{1} = varargout{1}(:, idx);
      varargout{2} = diag(d(idx));
    end
  end
end
