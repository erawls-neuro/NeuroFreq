function yes = nf_desktop()
% Octave uses Qt dialogs whereas MATLAB's interactive installer uses AWT.
%
% Return whether interactive installer dialogs can be shown in the current MATLAB or
% Octave session.
if exist('OCTAVE_VERSION','builtin')
    yes = isguirunning();
else
    yes = usejava('desktop') && usejava('awt');
end
end
