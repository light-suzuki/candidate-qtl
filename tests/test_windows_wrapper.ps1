$ErrorActionPreference = 'Stop'
$scripts = Join-Path $PSScriptRoot '..\scripts'

# Capture the real wrapper's WSL invocation without requiring a Linux installation.
& {
    if (-not (Get-PSDrive D -ErrorAction SilentlyContinue)) {
        New-PSDrive -Name D -PSProvider FileSystem -Root $env:TEMP | Out-Null
    }
    function Resolve-Path { [pscustomobject]@{ Path = 'D:\lab work\candidate-qtl' } }
    function Test-Path { param($LiteralPath) $LiteralPath -eq 'D:\lab work\primerblast-oss' }
    function wsl.exe { $args[-1]; $global:LASTEXITCODE = 0 }
    $command = & "$scripts\candidate-qtl.ps1" doctor --json
    foreach ($part in @("cd '/mnt/d/lab work/candidate-qtl'",
                        "PRIMERBLAST_OSS_ROOT='/mnt/d/lab work/primerblast-oss'",
                        "PYTHONPATH='/mnt/d/lab work/candidate-qtl/src'",
                        "python3 -m candidate_qtl 'doctor' '--json'")) {
        if (-not $command.Contains($part)) { throw "Missing $part in $command" }
    }
}

$profileRoot = Join-Path $env:TEMP ([guid]::NewGuid().ToString('N'))
$previousProfile = $env:USERPROFILE
try {
    $env:USERPROFILE = $profileRoot
    & {
        function Resolve-Path { [pscustomobject]@{ Path = "C:\lab's files\candidate-qtl" } }
        & "$scripts\install-local.ps1"
    }
    $wrapper = Get-Content -Raw -LiteralPath "$profileRoot\.local\bin\candidate-qtl.ps1"
    if (-not $wrapper.Contains("lab''s files")) { throw "Unescaped path in installed wrapper" }
    [void][scriptblock]::Create($wrapper)
} finally {
    $env:USERPROFILE = $previousProfile
    if (Test-Path -LiteralPath $profileRoot) { Remove-Item -LiteralPath $profileRoot -Recurse -Force }
}
