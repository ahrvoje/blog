# Makes the Zenodo record of the paper "The Capacitance of a Cube to 100 Decimal Places".
#   pwsh publish.ps1 -ReserveOnly   # make the draft, or use the draft of deposition.json; print the reserved DOI
#   pwsh publish.ps1 -NewVersion -ReserveOnly   # when the record of deposition.json is published: make the draft of its next version
#   pwsh publish.ps1                # copy the files here, upload them, set the metadata, verify the draft
#   pwsh publish.ps1 -Publish       # verify the draft against the files of this folder and publish it
# A published record cannot be changed or removed. Read the PDF before the run with -Publish.
# The token comes from the environment variable ZENODO_TOKEN. The script does not print it and does not write it.
# Each network call has a time limit.
param([string]$TokenVariable = "ZENODO_TOKEN", [string]$Version = "2", [string]$Date = "2026-12-06", [switch]$NewVersion, [switch]$ReserveOnly, [switch]$Publish)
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

# 1. draft: one record only; a second run uses the draft of deposition.json
if (Test-Path deposition.json) {
    $dep = Invoke-Zenodo GET "$api/$((Get-Content deposition.json -Raw | ConvertFrom-Json).id)" $null
    if ($dep.submitted -and $NewVersion) {
        # the author asked for a new version: a draft of the next version of the published record
        $old = $dep.id
        $nv = Invoke-Zenodo POST "$api/$old/actions/newversion" $null
        $draftUrl = $nv.links.latest_draft
        if (-not $draftUrl) { throw "No draft of a new version in the answer." }
        $dep = Invoke-Zenodo GET $draftUrl $null
        if ($dep.submitted -or $dep.id -eq $old) { throw "The new version is not a draft." }
        @{ id = $dep.id } | ConvertTo-Json | Set-Content deposition.json
    }
} else {
    $dep = Invoke-Zenodo POST $api @{}
    @{ id = $dep.id } | ConvertTo-Json | Set-Content deposition.json
}
if ($dep.submitted) { throw "Deposition $($dep.id) is published. A new version needs a decision of the author." }
$doi = $dep.metadata.prereserve_doi.doi
if ($doi -notmatch '^10\.\d+/zenodo\.\d+$') { throw "No reserved DOI in the answer." }
"Draft $($dep.id), DOI $doi"
if ($ReserveOnly) { return }

# 2. the files of the record, and the 100 places from the lead formula of the post
$releaseFiles = "cube_capacitance_100.pdf", "cube100-programs.zip"
$md = (Get-Content ..\index.md -Raw).Replace("`r", "")
if ($md -notmatch "(?m)^doi: $([regex]::Escape($doi))$") { throw "The post does not have the reserved DOI in its front matter." }
$lead = [regex]::Match($md, '\\kappa\\approx0\.([\s\S]*?)\\end\{aligned\}')
if (-not $lead.Success) { throw "Lead formula not found in the post." }
$places = $lead.Groups[1].Value -replace '\D', ''
if ($places.Length -ne 100) { throw "The lead formula has $($places.Length) digits, not 100." }
$rows = (0..19 | ForEach-Object { $places.Substring(5 * $_, 5) }) -join " "
if (-not $Publish) { foreach ($f in $releaseFiles) { Copy-Item "..\$f" . -Force } }

# 3. metadata
$meta = @{ metadata = @{
    title            = "The Capacitance of a Cube to 100 Decimal Places"
    upload_type      = "publication"
    publication_type = "preprint"
    publication_date = $Date
    version          = $Version
    creators         = @(
        @{ name = "Abraham, Hrvoje" }
        @{ name = "Fable 5.2"; affiliation = "Language model of Anthropic" }
        @{ name = "GPT-6.2 Astra"; affiliation = "Language model of OpenAI" }
    )
    description      = "<p>For an isolated conducting cube of side s, the capacitance is 4π ε₀ s times a dimensionless constant κ. We estimate κ = 0.$rows (100 decimal places, in groups of 5).</p><p>The method is Ramm's iteration on a mesh that gets smaller toward the edges by a factor 4 for each interval, with 189 or 192 Gauss nodes for each interval. The kernel is a sum of 14 412 Gaussians. A hierarchy of blocks applies it, and all matrix products are exact sums of products of 20-bit limbs. A Chebyshev recurrence makes the steps, and weights near the equilibrium charge read the field. Two meshes give the same 100 places and differ by 4.2 × 10⁻¹⁰². An error model with two terms gives this difference to 0.13 %. The estimated error of the 100-place value is 3 × 10⁻¹⁰¹. It is an estimate and not a proved bound.</p><p>Version 2 adds a second program that makes all stages on a graphics processor, with exact matrix products in residue arithmetic. It gives the same readings at each step to 3 × 10⁻¹¹⁷. The value and the numbers of version 1 are not changed.</p><p>The record has the paper and a package with the programs, the records of the run and the logs.</p>"
    access_right     = "open"
    license          = "cc-by-4.0"
    keywords         = @("capacitance", "cube", "Ramm's iteration", "boundary integral equation", "Nyström method", "graded mesh", "sum of Gaussians", "Chebyshev iteration", "multiple-precision arithmetic", "BLAS")
    related_identifiers = @(
        @{ identifier = "10.5281/zenodo.24722092"; relation = "continues" }
        @{ identifier = "https://github.com/ahrvoje/blog/tree/main/cube100"; relation = "isSupplementedBy" }
    )
    prereserve_doi   = $true
} }

if (-not $Publish) {
    # 4. upload (a file with the same name and the same checksum stays)
    foreach ($f in $releaseFiles) {
        $remote = @($dep.files | Where-Object filename -eq $f)
        if ($remote.Count -eq 1 -and ($remote[0].checksum -replace '^md5:', '') -eq (Get-FileHash -LiteralPath $f -Algorithm MD5).Hash) { continue }
        foreach ($r in $remote) { Invoke-Zenodo DELETE "$api/$($dep.id)/files/$($r.id)" $null | Out-Null; "Removed the file of the earlier version: $f" }
        Invoke-RestMethod -Method PUT -Uri "$($dep.links.bucket)/$f" -Headers $auth -InFile $f -ContentType "application/octet-stream" -TimeoutSec 600 | Out-Null
        "Uploaded $f"
    }
    Invoke-Zenodo PUT "$api/$($dep.id)" $meta | Out-Null
    "Metadata set"
}

# 5. verify the saved draft against this folder
$ready = Invoke-Zenodo GET "$api/$($dep.id)" $null
if ($ready.submitted -or $ready.metadata.title -cne $meta.metadata.title -or $ready.metadata.version -ne $Version -or
    $ready.metadata.description.Trim() -cne $meta.metadata.description -or $ready.metadata.prereserve_doi.doi -ne $doi) {
    throw "The metadata of the draft differs from this script."
}
if ($ready.metadata.creators.Count -ne 3) { throw "Unexpected number of creators in the draft." }
for ($i = 0; $i -lt 3; $i++) {
    if ($ready.metadata.creators[$i].name -cne $meta.metadata.creators[$i].name) { throw "Unexpected creator at position $($i + 1)." }
}
if ($ready.files.Count -ne $releaseFiles.Count) { throw "Unexpected number of files in the draft." }
foreach ($f in $releaseFiles) {
    $remote = @($ready.files | Where-Object filename -eq $f)
    if ($remote.Count -ne 1 -or ($remote[0].checksum -replace '^md5:', '') -ne (Get-FileHash -LiteralPath $f -Algorithm MD5).Hash) { throw "Checksum mismatch for $f." }
}
"Verified draft $($dep.id), DOI ${doi}: $($releaseFiles -join ', ')"
if (-not $Publish) { "Not published. Read the PDF, then run: pwsh publish.ps1 -Publish"; return }

# 6. publish
$pub = Invoke-Zenodo POST "$api/$($dep.id)/actions/publish" $null
if ($pub.doi -ne $doi) { throw "Published DOI $($pub.doi) differs from the reserved DOI $doi." }
"Published: https://doi.org/$doi"
