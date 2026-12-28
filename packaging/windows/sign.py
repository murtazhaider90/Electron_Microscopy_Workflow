"""Authenticode signing. Does nothing, and says so, unless the owner supplies a certificate.

Set ``EMW_SIGN_THUMBPRINT`` to the SHA-1 thumbprint of a code-signing certificate in the Windows
certificate store of the current user. Tokens and cloud signing services appear there through
their driver, and the workflow imports a PFX file from the repository secrets. A private key
never belongs in the repository, on a command line or in a log.
"""

import os
import re
import shutil
import subprocess
from pathlib import Path

TIMESTAMP_SERVER = "http://timestamp.digicert.com"  # the reply is signed, so plain HTTP is usual


def find_signtool():
    found = shutil.which("signtool")
    if found:
        return found
    kits = Path(os.environ.get("PROGRAMFILES(X86)", r"C:\Program Files (x86)")) / "Windows Kits" / "10" / "bin"
    candidates = sorted(kits.glob("10.*/x64/signtool.exe"), key=lambda p: [int(n) for n in p.parts[-3].split(".")])
    if not candidates:
        raise RuntimeError("A certificate was supplied, but signtool.exe of the Windows SDK was not found")
    return str(candidates[-1])


class Signer:
    def __init__(self, thumbprint="", tool="", timestamp=TIMESTAMP_SERVER):
        if thumbprint and not re.fullmatch(r"[0-9A-Fa-f]{40}", thumbprint):
            raise ValueError("EMW_SIGN_THUMBPRINT must be the 40 hexadecimal digits of a certificate")
        self.thumbprint, self.tool, self.timestamp = thumbprint, tool, timestamp

    @classmethod
    def from_environment(cls):
        thumbprint = os.environ.get("EMW_SIGN_THUMBPRINT", "").strip()
        timestamp = os.environ.get("EMW_SIGN_TIMESTAMP", "").strip() or TIMESTAMP_SERVER
        return cls(thumbprint, find_signtool() if thumbprint else "", timestamp)

    @property
    def active(self):
        return bool(self.thumbprint)

    @property
    def description(self):
        if self.active:
            return f"Signed with the certificate {self.thumbprint.upper()}."
        return "NOT SIGNED: no code-signing certificate was supplied."

    def _command(self):
        return [self.tool, "sign", "/sha1", self.thumbprint, "/fd", "SHA256", "/tr", self.timestamp, "/td", "SHA256"]

    def sign(self, path):
        if self.active:
            subprocess.run([*self._command(), str(path)], check=True)
            self.check(path)

    def check(self, path):
        """Windows itself must accept the signature. A failure stops the build."""
        if self.active:
            subprocess.run([self.tool, "verify", "/pa", "/tw", str(path)], check=True)

    def inno_options(self):
        """Let Inno Setup sign the installer and the uninstaller. ``$q`` and ``$f`` are its quote and file."""
        if not self.active:
            return []
        tool, *options = self._command()
        return ["/DSign", f"/Semw=$q{tool}$q {' '.join(options)} $f"]
