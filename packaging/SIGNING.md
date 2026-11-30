# Publisher signing setup

No publisher credentials are included in source or release assets. The currently
published research previews use an ad-hoc Mac signature and unsigned Windows EXEs.
The helpers below are prepared but cannot be exercised end-to-end without the
publisher's certificates and account setup.

## macOS

The account holder needs Apple Developer Program access and a **Developer ID
Application** certificate with its private key installed in Keychain. Verify it
with `security find-identity -v -p codesigning`. Use Apple’s instructions to store
notarytool credentials in a Keychain profile; do not place passwords in source.

```sh
python3 packaging/macos/build_macos.py --signing-identity "Developer ID Application: Your Name (TEAMID)"
python3 packaging/macos/smoke_test.py dist/PastraStack.app
python3 packaging/macos/create_dmg.py dist/PastraStack.app dist/PastraStack-signed.dmg
python3 packaging/macos/notarize_dmg.py dist/PastraStack-signed.dmg --identity "Developer ID Application: Your Name (TEAMID)" --keychain-profile pastrastack-notary
```

PyInstaller applies the supplied identity and hardened runtime to bundled code.
The notarization helper rejects an ad-hoc app, signs the disk image, waits for
Apple's acceptance, staples and validates the ticket, and checks Gatekeeper.
Only publish after all steps succeed. Recompute checksums after stapling.

## Windows

Obtain a publicly trusted code-signing certificate/private-key provider or a
signing-service account. Identity verification and any paid enrollment must be
completed by the publisher. The local helper uses a certificate in the current
user's Windows certificate store, including a compatible hardware provider:

```powershell
python packaging/windows/build_windows.py
./packaging/windows/sign_windows.ps1 -CertificateThumbprint YOUR_CERTIFICATE_THUMBPRINT -SignTool 'C:/path/to/Windows SDK/signtool.exe'
.venv-app/Scripts/python packaging/macos/smoke_test.py dist/PastraStack
.venv-app/Scripts/python packaging/windows/smoke_gui.py dist/PastraStack
```

It signs and timestamps both PastraStack executables and verifies their trust.
Package the complete folder only after verification and smoke tests. For a cloud
signing service, use that provider's authenticated client; the local helper does
not provision an account or export a private key. Signing does not guarantee
immediate SmartScreen reputation.

References: [Apple Developer ID](https://developer.apple.com/developer-id/),
[Apple notarization workflow](https://developer.apple.com/documentation/security/customizing-the-notarization-workflow/),
[PyInstaller macOS signing](https://pyinstaller.org/en/stable/feature-notes.html),
[Microsoft signing options](https://learn.microsoft.com/en-us/windows/apps/package-and-deploy/code-signing-options),
[SignTool](https://learn.microsoft.com/en-us/windows/win32/seccrypto/using-signtool-to-sign-a-file).
