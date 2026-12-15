; Inno Setup script for the Graded Multilayer Reflectivity Windows installer.
;
; Prerequisites:
;   1. Build dist\GradMultilayer.exe with:
;        pyinstaller packaging\gradmultilayer.spec
;   2. Install Inno Setup 6 (https://jrsoftware.org/isinfo.php).
;   3. Compile this script:
;        iscc packaging\installer.iss
;
; The installer asks for the installation directory (the standard directory
; selection page) and offers an optional desktop shortcut (a "Tasks" checkbox).

#define MyAppName "Graded Multilayer Reflectivity"
#define MyAppVersion "1.0.1"
#define MyAppPublisher "R. M. Feshchenko"
#define MyAppExeName "GradMultilayer.exe"

[Setup]
; Unique application identifier (do not change between releases)
AppId={{A9C4F2E8-6D3B-4F7A-9B5E-1C2D3E4F5A6B}
AppName={#MyAppName}
AppVersion={#MyAppVersion}
AppPublisher={#MyAppPublisher}
DefaultDirName={autopf}\GradMultilayer
DefaultGroupName={#MyAppName}
DisableProgramGroupPage=yes
; The directory-selection page is shown by default; keep it so the user
; chooses where to install.
PrivilegesRequiredOverridesAllowed=dialog
OutputDir=output
OutputBaseFilename=GradMultilayer-{#MyAppVersion}-setup
Compression=lzma
SolidCompression=yes
WizardStyle=modern
LicenseFile=..\LICENSE
; No need for an uninstall icon in the Start Menu folder (program group is
; disabled); the uninstaller is registered in Add/Remove Programs automatically.
ArchitecturesInstallIn64BitMode=x64compatible

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
; Optional desktop shortcut, unchecked by default.
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; \
    GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked

[Files]
Source: "..\dist\GradMultilayer.exe"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\LICENSE"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\README.md"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{autoprograms}\{#MyAppName}"; Filename: "{app}\{#MyAppExeName}"
Name: "{autodesktop}\{#MyAppName}"; Filename: "{app}\{#MyAppExeName}"; \
    Tasks: desktopicon

[Run]
Filename: "{app}\{#MyAppExeName}"; \
    Description: "{cm:LaunchProgram,{#StringChange(MyAppName, '&', '&&')}}"; \
    Flags: nowait postinstall skipifsilent
