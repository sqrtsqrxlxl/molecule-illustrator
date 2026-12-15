# Keep absolute developer paths out of generated OpenGL bindings.
$ErrorActionPreference = "Stop"
Push-Location $PSScriptRoot
$previous = $env:CARGO_ENCODED_RUSTFLAGS
try {
    $options = @("--remap-path-prefix=$PSScriptRoot=.", "--remap-path-prefix=$HOME=developer")
    if ($previous) { $options = @($previous) + $options }
    $env:CARGO_ENCODED_RUSTFLAGS = $options -join [char]31
    cargo build --release --locked
    if ($LASTEXITCODE -ne 0) { throw "Release build failed." }
    cargo test --release --locked
    if ($LASTEXITCODE -ne 0) { throw "Release tests failed." }
    $binary = Join-Path $PSScriptRoot "target/release/bondpaper.exe"
    $data = [System.Text.Encoding]::ASCII.GetString([System.IO.File]::ReadAllBytes($binary))
    if ($data.Contains($PSScriptRoot) -or $data.Contains($HOME)) {
        throw "Unexpected developer path in executable."
    }
    Get-FileHash -LiteralPath $binary
} finally {
    $env:CARGO_ENCODED_RUSTFLAGS = $previous
    Pop-Location
}
