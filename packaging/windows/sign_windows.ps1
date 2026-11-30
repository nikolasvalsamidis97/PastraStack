# Use an existing code-signing certificate/private key in the Windows user store.
param(
    [Parameter(Mandatory=$true)][string]$CertificateThumbprint,
    [string]$AppDirectory = "dist/PastraStack",
    [string]$SignTool = "signtool.exe",
    [string]$TimestampUrl = "http://timestamp.digicert.com"
)
$ErrorActionPreference = "Stop"
$certificate = Get-Item "Cert:\CurrentUser\My\$CertificateThumbprint"
if (-not $certificate.HasPrivateKey -or $certificate.NotAfter -le (Get-Date)) {
    throw "An unexpired code-signing certificate with an accessible private key is required."
}
foreach ($name in @("PastraStack.exe", "PastraStackWorker.exe")) {
    $file = Join-Path $AppDirectory $name
    if (-not (Test-Path $file)) { throw "Missing bundled executable: $file" }
    & $SignTool sign /sha1 $CertificateThumbprint /s My /fd SHA256 /tr $TimestampUrl /td SHA256 $file
    if ($LASTEXITCODE -ne 0) { throw "Signing failed: $file" }
    & $SignTool verify /pa /all /v $file
    if ($LASTEXITCODE -ne 0) { throw "Signature verification failed: $file" }
    if ((Get-AuthenticodeSignature $file).Status -ne 'Valid') { throw "Untrusted signature: $file" }
}
Write-Host "Both executables signed and verified. Re-run bundled smoke tests before packaging."
