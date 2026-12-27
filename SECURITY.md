# Security

Report a vulnerability privately with **Report a vulnerability** on the
[Security page](https://github.com/murtazhaider90/Electron_Microscopy_Workflow/security),
not in a public issue. If that button is missing, open an issue that says only that you have
a security report, without details, and you will get a private contact. Only the newest
release receives fixes.

**Files.** The workbench works offline and sends nothing over the network. Opening a structure,
project or image never runs code from it. Files are checked for size, type and content before they
are used, and a file that fails is refused with a reason. The parsers of ASE, Pillow and NumPy are
large, so keep the program up to date.

**Scripts are different.** A Python script has all of your rights: it can read, change, delete and
send your files. It runs in its own process, but that is not a sandbox. Run only scripts that you
wrote or trust. The program never starts one by itself.

**Checking a download.** Windows warns about the installer because it is not signed yet. Each release
has `SHA256SUMS.txt`. Releases built from version 2.2 on also have a statement signed by GitHub that
says from which commit they were built:

```
gh attestation verify ElectronMicroscopyWorkbench-Setup.exe --repo murtazhaider90/Electron_Microscopy_Workflow
```

What is protected, how it is tested and what remains is in the [threat model](docs/THREAT_MODEL.md).
