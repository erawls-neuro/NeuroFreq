function events = hnf_pop_epoch_events(events)
% HNF_POP_EPOCH_EVENTS  Convert channel-independent epoch event identifiers into the cell form accepted by pop_epoch.
%
% Transform numerical or text trigger collections into the cell representation
% consumed by EEGLAB's pop_epoch.
if isstring(events)
    events = cellstr(events);
elseif ischar(events)
    events = {events};
elseif isnumeric(events)
    events = num2cell(events);
end
end
