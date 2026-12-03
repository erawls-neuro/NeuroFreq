param([string]$ArgumentFile)
$ErrorActionPreference = 'Stop'
# CRT quoting for a Windows executable started with UseShellExecute=false.
function Quote-Argument([string]$s) {
    return '"' + (($s -replace '(\\*)"', '$1$1\"') -replace '(\\+)$', '$1$1') + '"'
}
try {
    $q = [IO.File]::ReadAllText($ArgumentFile) | ConvertFrom-Json
    $a = @($q.argv)
    $info = New-Object System.Diagnostics.ProcessStartInfo
    $info.FileName = $a[0]
    $info.Arguments = (($a | Select-Object -Skip 1 | ForEach-Object { Quote-Argument $_ }) -join ' ')
    $info.UseShellExecute = $false
    $info.RedirectStandardOutput = $true
    $info.RedirectStandardError = $true
    $info.CreateNoWindow = $true
    $p = [Diagnostics.Process]::Start($info)
    $p.BeginErrorReadLine()
    $file = [IO.File]::Create($q.output)
    try {
        $timer = [Diagnostics.Stopwatch]::StartNew()
        $pump = $p.StandardOutput.BaseStream.CopyToAsync($file)
        while (!$p.HasExited -or !$pump.IsCompleted) {
            if ($file.Length -gt $q.maxBytes) { if (!$p.HasExited) {$p.Kill()}; exit 125 }
            if ($timer.Elapsed.TotalSeconds -ge $q.timeout) { if (!$p.HasExited) {$p.Kill()}; exit 124 }
            Start-Sleep -Milliseconds 40
        }
        $pump.GetAwaiter().GetResult(); exit $p.ExitCode
    } finally { $file.Dispose(); $p.Dispose() }
} catch { exit 127 }
