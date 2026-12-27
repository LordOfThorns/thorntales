# build-lingua-apk.ps1
# Builds the Solitaire Lingua Android app without Gradle or Android Studio:
# javac + aapt2 + d8 + zipalign + apksigner from the Android SDK, JDK from JAVA_HOME / PATH.
#
#   android/lingua/            manifest, Java source, resources, web shell (index.html, app.js, app.css)
#   assets/lingua-game.js, lingua-decks-de.js, lingua-speed.js, lingua.css, i18n.js, fonts/   copied into the app as they are on the site
#   _build/lingua/             scratch folder (gitignored)
#   _private/lingua-release.jks + lingua-keystore.txt    signing key, made on the first run (gitignored).
#                              Keep them: an app signed with another key can't update the installed one.
#   assets/lingua/thorntales-lingua.apk                  the result, linked from lingua.html
#
# Raise android:versionCode / versionName in android/lingua/AndroidManifest.xml for a new release.

$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
$app = Join-Path $root 'android\lingua'
$work = Join-Path $root '_build\lingua'
$out = Join-Path $root 'assets\lingua\thorntales-lingua.apk'
$priv = Join-Path $root '_private'

function Step($msg) { Write-Host "== $msg" -ForegroundColor Yellow }
function Run($exe, [string[]]$argv) {
  & $exe @argv
  if ($LASTEXITCODE -ne 0) { throw "$([IO.Path]::GetFileName($exe)) failed ($LASTEXITCODE)" }
}

# ---------- tools ----------
$sdk = $env:ANDROID_HOME
if (-not $sdk) { $sdk = $env:ANDROID_SDK_ROOT }
if (-not $sdk) { $sdk = Join-Path $env:LOCALAPPDATA 'Android\Sdk' }
if (-not (Test-Path $sdk)) { throw "Android SDK not found (set ANDROID_HOME)" }

$bt = Get-ChildItem (Join-Path $sdk 'build-tools') -Directory |
  Sort-Object { [version]($_.Name -replace '[^0-9.].*$', '') } | Select-Object -Last 1
$plat = Get-ChildItem (Join-Path $sdk 'platforms') -Directory |
  Where-Object { Test-Path (Join-Path $_.FullName 'android.jar') } |
  Sort-Object { [int]($_.Name -replace '\D', '') } | Select-Object -Last 1
if (-not $bt -or -not $plat) { throw "build-tools or platforms missing in $sdk" }
$jar = Join-Path $plat.FullName 'android.jar'
$aapt2 = Join-Path $bt.FullName 'aapt2.exe'
$aapt = Join-Path $bt.FullName 'aapt.exe'
$d8jar = Join-Path $bt.FullName 'lib\d8.jar'
$zipalign = Join-Path $bt.FullName 'zipalign.exe'
$signjar = Join-Path $bt.FullName 'lib\apksigner.jar'

# The d8 of build-tools 33 fails on classes from javac 18+, so a JDK 11..17 is preferred
# (LINGUA_JDK overrides). The .bat wrappers of d8 and apksigner break on new JDKs
# (java.ext.dirs), so the jars are run directly.
$jdk = $env:LINGUA_JDK
if (-not $jdk) {
  $jdk = Get-ChildItem 'C:\Program Files\Java', 'C:\Program Files\Eclipse Adoptium', 'C:\Program Files\Zulu', 'C:\Program Files\Microsoft' -Directory -ErrorAction SilentlyContinue |
    Where-Object { $_.Name -match '(jdk|zulu)-?(1[1-7])([^0-9]|$)' -and (Test-Path (Join-Path $_.FullName 'bin\javac.exe')) } |
    Sort-Object { [int]([regex]::Match($_.Name, '1[1-7]').Value) } | Select-Object -Last 1 -ExpandProperty FullName
}
if (-not $jdk) { $jdk = $env:JAVA_HOME }
if (-not $jdk) { throw 'No JDK found (set LINGUA_JDK to a JDK 11..17)' }
$java = Join-Path $jdk 'bin\java.exe'
$javac = Join-Path $jdk 'bin\javac.exe'
$keytool = Join-Path $jdk 'bin\keytool.exe'
Write-Host "SDK: $sdk  build-tools $($bt.Name)  $($plat.Name)  JDK: $jdk"

# ---------- clean ----------
if (Test-Path $work) { Remove-Item $work -Recurse -Force }
New-Item -ItemType Directory -Force -Path $work, "$work\assets", "$work\gen", "$work\classes", "$work\dex" | Out-Null

# ---------- web assets ----------
Step 'assets'
Copy-Item "$app\web\*" "$work\assets\" -Recurse
foreach ($f in 'lingua-game.js', 'lingua-decks-de.js', 'lingua-speed.js', 'lingua.css', 'i18n.js') { Copy-Item (Join-Path $root "assets\$f") "$work\assets\" }
# flat: aapt2 on Windows would store nested asset paths with backslashes
Copy-Item (Join-Path $root 'assets\fonts\*') "$work\assets\"

# ---------- resources + manifest ----------
Step 'aapt2'
Run $aapt2 @('compile', '--dir', "$app\res", '-o', "$work\res.zip")
Run $aapt2 @('link', '-o', "$work\base.apk", '-I', $jar,
  '--manifest', "$app\AndroidManifest.xml",
  '--min-sdk-version', '21', '--target-sdk-version', '33',
  '-A', "$work\assets", '--java', "$work\gen", "$work\res.zip")

# ---------- code ----------
Step 'javac'
$sources = @(Get-ChildItem "$app\src", "$work\gen" -Recurse -Filter *.java | ForEach-Object { $_.FullName })
Run $javac (@('-source', '8', '-target', '8', '-bootclasspath', $jar, '-encoding', 'UTF-8',
  '-nowarn', '-Xlint:-options', '-d', "$work\classes") + $sources)

Step 'd8'
$classes = @(Get-ChildItem "$work\classes" -Recurse -Filter *.class | ForEach-Object { $_.FullName })
Run $java (@('-cp', $d8jar, 'com.android.tools.r8.D8', '--release', '--lib', $jar, '--min-api', '21', '--output', "$work\dex") + $classes)

Step 'package'
Push-Location "$work\dex"
try { Run $aapt @('add', "$work\base.apk", 'classes.dex') } finally { Pop-Location }
Run $zipalign @('-p', '-f', '4', "$work\base.apk", "$work\aligned.apk")

# ---------- signing ----------
$ks = Join-Path $priv 'lingua-release.jks'
$pwFile = Join-Path $priv 'lingua-keystore.txt'
if (-not (Test-Path $ks)) {
  Step 'new signing key'
  New-Item -ItemType Directory -Force -Path $priv | Out-Null
  $pw = -join ((48..57) + (65..90) + (97..122) | Get-Random -Count 24 | ForEach-Object { [char]$_ })
  Run $keytool @('-genkeypair', '-keystore', $ks, '-alias', 'lingua', '-keyalg', 'RSA', '-keysize', '2048',
    '-validity', '12000', '-storepass', $pw, '-keypass', $pw, '-dname', 'CN=Thorntales, O=Thorntales')
  Set-Content -Path $pwFile -Value $pw -Encoding ASCII
}
$pw = (Get-Content $pwFile -Raw).Trim()

Step 'sign'
New-Item -ItemType Directory -Force -Path (Split-Path $out) | Out-Null
Run $java @('-jar', $signjar, 'sign', '--ks', $ks, '--ks-key-alias', 'lingua', '--ks-pass', "pass:$pw", '--key-pass', "pass:$pw",
  '--out', $out, "$work\aligned.apk")
Run $java @('-jar', $signjar, 'verify', $out)
if (Test-Path "$out.idsig") { Remove-Item "$out.idsig" }

$kb = [math]::Round((Get-Item $out).Length / 1KB)
Write-Host "Done: $out ($kb KB)" -ForegroundColor Green
