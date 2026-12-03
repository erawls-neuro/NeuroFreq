param([int]$TargetPid)
$ErrorActionPreference = 'Stop'
[Console]::OutputEncoding = New-Object System.Text.UTF8Encoding($false)
function Query-Class([string]$name) {
    if (Get-Command Get-CimInstance -ErrorAction SilentlyContinue) {
        Get-CimInstance -ClassName $name
    } else {
        Get-WmiObject -Class $name
    }
}
$processors = @(Query-Class 'Win32_Processor')
$os = Query-Class 'Win32_OperatingSystem'
$system = Query-Class 'Win32_ComputerSystem'
$process = Get-Process -Id $TargetPid
$affinity = $null
try { $affinity = [Convert]::ToString($process.ProcessorAffinity.ToInt64(),2) } catch {}
$features = @()
$inJob = $null
try {
    Add-Type -TypeDefinition @'
using System;
using System.Runtime.InteropServices;
public static class NFHostProbe {
    [DllImport("kernel32.dll")] public static extern bool IsProcessorFeaturePresent(uint feature);
    [DllImport("kernel32.dll")] public static extern bool IsProcessInJob(IntPtr process, IntPtr job, out bool result);
}
'@
    $table = @{6='sse';10='sse2';37='sse4.1';38='sse4.2';39='avx';40='avx2';41='avx512f';
               29='armv8';30='armv8crypto';66='i8mm';67='fp16';68='bf16';70='sme';71='sme2'}
    $features = @($table.Keys | Sort-Object | ForEach-Object {
        if ([NFHostProbe]::IsProcessorFeaturePresent($_)) { $table[$_] }
    })
    $result = $false
    if ([NFHostProbe]::IsProcessInJob($process.Handle,[IntPtr]::Zero,[ref]$result)) {
        $inJob = $result
    }
} catch {}
[pscustomobject]@{
    model = $processors[0].Name
    cores = @($processors | ForEach-Object { $_.NumberOfCores })
    threads = @($processors | ForEach-Object { $_.NumberOfLogicalProcessors })
    clock = $processors[0].CurrentClockSpeed
    maxclock = $processors[0].MaxClockSpeed
    total = $os.TotalVisibleMemorySize
    free = $os.FreePhysicalMemory
    affinity = $affinity
    machine = $system.Model
    isa = $features
    inJob = $inJob
} | ConvertTo-Json -Compress
