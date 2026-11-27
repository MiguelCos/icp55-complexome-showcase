[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)]
    [string]$Project,

    [Parameter(Mandatory = $true)]
    [string]$Config,

    [string]$Image = $(if ($env:COMPLEX_PROTEOFORM_TERMINOMICS_IMAGE) {
        $env:COMPLEX_PROTEOFORM_TERMINOMICS_IMAGE
    } elseif ($env:COMPLEXOME_IMAGE) {
        $env:COMPLEXOME_IMAGE
    } else {
        "complex-proteoform-terminomics:0.1.0"
    }),

    [switch]$DryRun,

    [Parameter(ValueFromRemainingArguments = $true)]
    [string[]]$PipelineArguments
)

$ErrorActionPreference = "Stop"
$projectPath = (Resolve-Path -LiteralPath $Project).Path.TrimEnd("\", "/")

if ([System.IO.Path]::IsPathRooted($Config)) {
    $configFullPath = (Resolve-Path -LiteralPath $Config).Path
} else {
    $configFullPath = (Resolve-Path -LiteralPath (Join-Path $projectPath $Config)).Path
}

$projectPrefix = $projectPath + [System.IO.Path]::DirectorySeparatorChar
if (-not $configFullPath.StartsWith($projectPrefix, [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "The config must be inside the mounted project directory: $projectPath"
}

$relativeConfig = $configFullPath.Substring($projectPrefix.Length).Replace("\", "/")
$dockerArguments = @(
    "run",
    "--rm",
    "--mount", "type=bind,source=$projectPath,target=/work",
    "--workdir", "/work",
    "--env", "COMPLEXOME_PROJECT_ROOT=/work",
    $Image,
    "--config", "/work/$relativeConfig"
)
$dockerArguments += $PipelineArguments

if ($DryRun) {
    $display = @("docker") + ($dockerArguments | ForEach-Object {
        if ($_ -match "\s") { '"' + $_.Replace('"', '\"') + '"' } else { $_ }
    })
    Write-Output ($display -join " ")
    exit 0
}

& docker @dockerArguments
exit $LASTEXITCODE

