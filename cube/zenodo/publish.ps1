# Publishes the paper on Zenodo and puts the DOI into the paper and the blog post.
#   pwsh publish.ps1                      # token from $env:ZENODO_TOKEN
#   pwsh publish.ps1 -TokenVariable NAME  # token from another variable
#   pwsh publish.ps1 -ReserveOnly         # return the reserved version DOI
#   pwsh publish.ps1 -DraftOnly -ReviewedPdfSha256 HASH  # upload and verify
#   pwsh publish.ps1 -ReviewedPdfSha256 HASH             # verify and publish
# Steps: draft (reserves the DOI) -> DOI into paper.tex -> new PDF -> upload ->
# metadata -> publish -> DOI into ../index.md -> site build.
# A draft made by an earlier run is used again (deposition.json), so a second run
# does not make a second record. If the record of deposition.json is published, the
# run makes a draft of its next version, with a new DOI, and publishes that.
# Each network call and each build has a time limit.
param([string]$TokenVariable = "ZENODO_TOKEN", [string]$License = "cc-by-4.0", [string]$Version = "12", [string]$Date = "2026-11-30", [string]$ReviewedPdfSha256, [switch]$ReserveOnly, [switch]$DraftOnly)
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
function Set-BlogDoiInText([string]$markdown, [string]$doi) {
    $front = [regex]::Match($markdown, '\A---\r?\n[\s\S]*?\r?\n---(?=\r?\n|$)')
    $doiLine = [regex]'(?m)^doi:[ \t]*\S+[ \t]*(?=\r?$)'
    if (-not $front.Success -or $doiLine.Matches($front.Value).Count -ne 1) { throw "Expected one DOI in the blog front matter." }
    return $doiLine.Replace($front.Value, "doi: $doi") + $markdown.Substring($front.Length)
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
if ($ReserveOnly) { return }

# 2. DOI into the paper, new PDF
$tex = Get-Content ..\paper.tex -Raw
$md = Get-Content ..\index.md -Raw
$result = "0.660678154099567999156290145458399859553182"
if (-not ($tex.Replace('\,','').Contains($result) -and $md.Replace('\,','').Contains($result))) {
    throw "The paper and the blog must contain the reported 42-place value."
}
$null = Set-BlogDoiInText $md $doi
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
$archives = "ramm-part-iv.zip", "ramm-refinement.zip"
foreach ($f in $sources + $pictures + $archives) { Copy-Item "..\$f" . -Force }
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
$releaseFiles = @("cube_capacitance.pdf", "paper.tex") + $sources + $pictures + $archives
foreach ($f in $releaseFiles) {
    $remote = @($dep.files | Where-Object filename -eq $f)
    if ($remote.Count -eq 1 -and ($remote[0].checksum -replace '^md5:', '') -eq (Get-FileHash -LiteralPath $f -Algorithm MD5).Hash) {
        continue
    }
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
    creators         = @(
        @{ name = "Abraham, Hrvoje" }
        @{ name = "Fable 5.2"; affiliation = "Language model of Anthropic" }
        @{ name = "GPT-6.2 Astra"; affiliation = "Language model of OpenAI" }
    )
    description      = "<p>For an isolated conducting cube of side s, the capacitance is 4π ε₀ s times a dimensionless constant. We estimate this constant as $result, rounded to 42 decimal places. We evaluated Ramm's surface integral on two meshes with 72 nodes per interval on 48 layers and 96 nodes per interval on 64 layers. The estimates differ by 3.25 × 10⁻⁴⁴. They agree when rounded to 42 places and differ at 43.</p><p>The finest Ramm run used 37,748,736 potential values and 251 fractional bits. Its solver took 32 minutes and 5 seconds on a 16 GB GeForce RTX 4080 with host memory. The record includes the paper, GPU source, mesh settings and saved integer results. Separate variational bounds give a rigorous interval for the continuum capacitance.</p><p>Version $Version updates the references for Ramm's method. The <a href=`"https://www.math.ksu.edu/~ramm/papers/57j.pdf#page=3`">English translation of his 1970 paper</a> gives the original formula. In <a href=`"https://www.math.ksu.edu/~ramm/papers/476.pdf#page=43`">section 3.1 of his book</a>, equations (3.11), (3.12) and (3.14) give the density update, the capacitance estimate and its convergence bound. <a href=`"https://arxiv.org/pdf/math/0301386#page=38`">Boikov and Ramm</a> state the iteration in equations (9.1)–(9.3).</p>"
    access_right     = "open"
    license          = $License
    keywords         = @("capacitance", "cube", "Ramm's method", "variational method", "method of moments", "boundary elements", "hp version", "Cholesky factorization", "conjugate gradient method", "graphics processing unit", "Ozaki scheme")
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
$expectedCreators = $meta.metadata.creators
$savedCreators = $ready.metadata.creators
if ($savedCreators.Count -ne $expectedCreators.Count) { throw "Unexpected draft creator count." }
for ($i = 0; $i -lt $expectedCreators.Count; $i++) {
    if ($savedCreators[$i].name -cne $expectedCreators[$i].name) { throw "Unexpected draft creator at position $($i + 1)." }
}
if ($ready.files.Count -ne $releaseFiles.Count) { throw "Unexpected draft file count." }
foreach ($name in $releaseFiles) {
    $remote = @($ready.files | Where-Object filename -eq $name)
    $localHash = (Get-FileHash -LiteralPath $name -Algorithm MD5).Hash
    if ($remote.Count -ne 1 -or ($remote[0].checksum -replace '^md5:', '') -ne $localHash) { throw "Draft checksum mismatch for $name." }
}
if ($DraftOnly) { "Verified draft $($dep.id), DOI $doi"; return }

# 5. publish
$pub = Invoke-Zenodo POST "$api/$($dep.id)/actions/publish" $null
if ($pub.doi -ne $doi) { throw "Published DOI $($pub.doi) differs from the reserved DOI $doi." }
"Published: https://doi.org/$doi"

# 6. DOI into the blog post, site build
if (-not $ReviewedPdfSha256) {
    Copy-Item paper.tex, cube_capacitance.pdf .. -Force
}
$md = Get-Content ..\index.md -Raw
$withDoi = Set-BlogDoiInText $md $doi
if ($withDoi -cne $md) {
    Set-Content ..\index.md $withDoi -NoNewline -Encoding utf8
}
Push-Location ..\..
try {
    $p = Start-Process npm.cmd -ArgumentList "run", "build" -NoNewWindow -PassThru
    if (-not $p.WaitForExit(120000)) { $p.Kill(); throw "The site build passed its time limit." }
    if ($p.ExitCode -ne 0) { throw "The site build failed with exit code $($p.ExitCode)." }
} finally { Pop-Location }
"Done. DOI: $doi"
