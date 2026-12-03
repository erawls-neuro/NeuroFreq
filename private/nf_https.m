function url = nf_https(url)
% Upgrade an HTTP download address to HTTPS and reject unrecognized schemes before
% handing the address to the package downloader.
url = regexprep(char(url), '^http://', 'https://', 'ignorecase');
if ~startsWith(lower(url), 'https://')
    error('NeuroFreq:DownloadURL', 'Expected an HTTPS download URL, got %s.', url);
end
end
