"""Submit a Developer ID signed DMG using credentials already stored in Keychain."""
import argparse
import json
from pathlib import Path
import plistlib
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dmg', type=Path)
    parser.add_argument('--identity', required=True, help='Developer ID Application certificate name')
    parser.add_argument('--keychain-profile', required=True, help='Existing notarytool Keychain profile name')
    args = parser.parse_args()
    if sys.platform != 'darwin' or not args.dmg.is_file():
        parser.error('Choose an existing DMG on macOS')
    if not args.identity.startswith('Developer ID Application:'):
        parser.error('A Developer ID Application identity is required')
    image = str(args.dmg.resolve())
    mounted = plistlib.loads(subprocess.check_output(['hdiutil', 'attach', '-readonly', '-nobrowse', '-plist', image]))
    volume = next(Path(x['mount-point']) for x in mounted['system-entities'] if 'mount-point' in x)
    try:
        app = str(volume/'PastraStack.app')
        subprocess.run(['codesign', '--verify', '--deep', '--strict', app], check=True)
        details = subprocess.run(['codesign', '-dvv', app], text=True, capture_output=True, check=True).stderr
        if f'Authority={args.identity}' not in details or 'runtime' not in details:
            parser.error('Rebuild the app with this Developer ID and hardened runtime before notarizing')
    finally:
        subprocess.run(['hdiutil', 'detach', str(volume)], check=True)
    subprocess.run(['codesign', '--force', '--sign', args.identity, '--timestamp', image], check=True)
    completed = subprocess.run(['xcrun', 'notarytool', 'submit', image, '--keychain-profile',
                               args.keychain_profile, '--wait', '--output-format', 'json'],
                              text=True, capture_output=True, check=True)
    result = json.loads(completed.stdout)
    print(json.dumps(result, indent=2))
    if result.get('status') != 'Accepted':
        raise SystemExit('Notarization did not succeed; do not publish this DMG as notarized.')
    subprocess.run(['xcrun', 'stapler', 'staple', image], check=True)
    subprocess.run(['xcrun', 'stapler', 'validate', image], check=True)
    subprocess.run(['spctl', '--assess', '--type', 'open', '--context', 'context:primary-signature', image], check=True)
    print('Notarized, stapled and assessed. Recompute the release checksum before upload.')


if __name__ == '__main__':
    main()
