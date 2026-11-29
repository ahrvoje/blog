# Publishes the paper on Zenodo and puts the DOI into the paper and the blog post.
#   pwsh publish.ps1                      # token from $env:ZENODO_TOKEN
#   pwsh publish.ps1 -TokenVariable NAME  # token from another variable
# Steps: draft (reserves the DOI) -> DOI into paper.tex -> new PDF -> upload ->
# metadata -> publish -> DOI into ../index.md -> site build.
# A draft made by an earlier run is used again (deposition.json), so a second run
# does not make a second record. If the record of deposition.json is published, the
# run makes a draft of its next version, with a new DOI, and publishes that.
# Each network call and each build has a time limit.
param([string]$TokenVariable = "ZENODO_TOKEN", [string]$License = "cc-by-4.0", [string]$Version = "9", [string]$Date = "2026-11-30", [string]$ReviewedPdfSha256)
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot
$token = [Environment]::GetEnvironmentVariable($TokenVariable)
if (-not $token) { throw "The variable $TokenVariable is empty in this process." }
$api = "https://zenodo.org/api/deposit/depositions"
$auth = @{ Authorization = "Bearer $token" }
function Invoke-Zenodo($method, $uri, $body) {
    $a = @{ Method = $method; Uri = $uri; Headers = $auth; TimeoutSec = 120 }
    if ($null -ne $body) { $a.Body = ($body | ConvertTo-Json -Depth 8); $a.ContentType = "application/json" }
    Invoke-RestMethod @a
}

# 1. draft
if (Test-Path deposition.json) {
    $id = (Get-Content deposition.json -Raw | ConvertFrom-Json).id
    $dep = Invoke-Zenodo GET "$api/$id" $null
    if ($dep.submitted) {
        if ($ReviewedPdfSha256) { throw "A reviewed PDF must be published from its existing draft." }
        # published: open the draft of the next version, and keep its id
        $new = Invoke-Zenodo POST "$api/$id/actions/newversion" $null
        $dep = Invoke-Zenodo GET $new.links.latest_draft $null
        @{ id = $dep.id } | ConvertTo-Json | Set-Content deposition.json
    }
} else {
    $dep = Invoke-Zenodo POST $api @{}
    @{ id = $dep.id } | ConvertTo-Json | Set-Content deposition.json
}
if ($dep.submitted) { throw "Deposition $($dep.id) is not a draft." }
$doi = $dep.metadata.prereserve_doi.doi
if ($doi -notmatch '^10\.\d+/zenodo\.\d+$') { throw "No reserved DOI in the answer." }
"Draft $($dep.id), DOI $doi"

# 2. DOI into the paper, new PDF
$tex = Get-Content ..\paper.tex -Raw
if ($ReviewedPdfSha256) {
    if (-not $tex.Contains("\newcommand{\recorddoi}{$doi}")) { throw "The reviewed source does not contain the reserved DOI." }
    if ((Get-FileHash ..\cube_capacitance.pdf).Hash -ne $ReviewedPdfSha256) { throw "The PDF differs from the reviewed proof." }
    Copy-Item ..\paper.tex, ..\cube_capacitance.pdf . -Force
} else {
    $tex = [regex]::Replace($tex, '\\newcommand\{\\recorddoi\}\{[^}]*\}', { "\newcommand{\recorddoi}{$doi}" })
    if (-not $tex.Contains("\newcommand{\recorddoi}{$doi}")) { throw "The DOI definition is missing in the paper." }
    Set-Content paper.tex $tex -NoNewline -Encoding utf8
}
$sources = "shells.jl", "patches.jl", "cg.jl", "tables3.jl", "ozaki.jl"
$pictures = "density_face.png", "density_quarter.png", "density_face_scale.png", "density_quarter_scale.png"
foreach ($f in $sources + $pictures) { Copy-Item "..\$f" . -Force }   # the paper needs the pictures
if (-not $ReviewedPdfSha256) {
    foreach ($pass in 1, 2) {
        $p = Start-Process pdflatex -ArgumentList "-interaction=nonstopmode", "-halt-on-error", "paper.tex" -NoNewWindow -PassThru -RedirectStandardOutput build.log -RedirectStandardError build.err
        if (-not $p.WaitForExit(300000)) { $p.Kill(); throw "pdflatex passed its time limit." }
        if ($p.ExitCode -ne 0) { throw "pdflatex failed, see build.log." }
    }
    Move-Item paper.pdf cube_capacitance.pdf -Force
    Remove-Item build.log, build.err, paper.aux, paper.log -ErrorAction SilentlyContinue
}

# 3. upload (a file with the same name is replaced)
foreach ($f in @("cube_capacitance.pdf", "paper.tex") + $sources + $pictures) {
    Invoke-RestMethod -Method PUT -Uri "$($dep.links.bucket)/$f" -Headers $auth -InFile $f -ContentType "application/octet-stream" -TimeoutSec 300 | Out-Null
    "Uploaded $f"
}

# 4. metadata
$meta = @{ metadata = @{
    title            = "The Capacitance of a Cube"
    upload_type      = "publication"
    publication_type = "preprint"
    publication_date = $Date
    version          = $Version
    creators         = @(@{ name = "Abraham, Hrvoje" }, @{ name = "Fable 5.2"; affiliation = "Language model of Anthropic" })
    description      = "<p>Version 9 extends the capacitance of the cube from 20 to 26 decimal places: 0.66067815409956799915629015, with an estimated absolute uncertainty of 1e-27. A new section moves the matrix products of the conjugate gradient solver to a consumer graphics processor (NVIDIA GeForce RTX 4080, 16 GB) as exact 8-bit integer products by the Ozaki scheme II, with residual replacement in quadruple precision. Six runs on finer meshes support the value, and two of them measure the mesh error directly. The record adds the programs tables3.jl and ozaki.jl. As in version 8, the paper derives the capacitance bound from Gauss's minimum-energy principle, follows the algebraic shell series through Richardson extrapolation, and compares dense Cholesky factorization and matrix-free conjugate gradient for the same graded Galerkin boundary element system. Appendices give the mesh-grading argument, closed-form patch integrals and floating-point checks.</p>"
    access_right     = "open"
    license          = $License
    keywords         = @("capacitance", "cube", "variational method", "method of moments", "boundary elements", "hp version", "Cholesky factorization", "conjugate gradient method", "graphics processing unit", "Ozaki scheme")
    related_identifiers = @(@{ identifier = "https://github.com/ahrvoje/blog/tree/main/cube"; relation = "isSupplementedBy" })
    prereserve_doi   = $true
} }
Invoke-Zenodo PUT "$api/$($dep.id)" $meta | Out-Null
"Metadata set"

# Check the saved draft before making it public.
$ready = Invoke-Zenodo GET "$api/$($dep.id)" $null
if ($ready.submitted -or $ready.metadata.version -ne $Version -or $ready.metadata.description.Trim() -cne $meta.metadata.description -or $ready.metadata.prereserve_doi.doi -ne $doi) {
    throw "Draft metadata differs from the intended release."
}
$releaseFiles = @("cube_capacitance.pdf", "paper.tex") + $sources + $pictures
if ($ready.files.Count -ne $releaseFiles.Count) { throw "Unexpected draft file count." }
foreach ($name in $releaseFiles) {
    $remote = @($ready.files | Where-Object filename -eq $name)
    $localHash = (Get-FileHash -LiteralPath $name -Algorithm MD5).Hash
    if ($remote.Count -ne 1 -or ($remote[0].checksum -replace '^md5:', '') -ne $localHash) { throw "Draft checksum mismatch for $name." }
}

# 5. publish
$pub = Invoke-Zenodo POST "$api/$($dep.id)/actions/publish" $null
if ($pub.doi -ne $doi) { throw "Published DOI $($pub.doi) differs from the reserved DOI $doi." }
"Published: https://doi.org/$doi"

# 6. DOI into the blog post, site build
$md = Get-Content ..\index.md -Raw
if (-not $md.Contains($doi)) {
    # the line "doi:" of the front matter gets the DOI of this version
    if ($md -notmatch '(?m)^doi: .*$') { throw "No doi line in the front matter of index.md." }
    $md = [regex]::Replace($md, '(?m)^doi: \S+', "doi: $doi")
    Set-Content ..\index.md $md -NoNewline -Encoding utf8
}
Push-Location ..\..
$p = Start-Process npm.cmd -ArgumentList "run", "build" -NoNewWindow -PassThru
if (-not $p.WaitForExit(120000)) { $p.Kill(); throw "The site build passed its time limit." }
Pop-Location
"Done. DOI: $doi"
