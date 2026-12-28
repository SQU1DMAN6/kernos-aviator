"""Verify the C bitmap payloads against the original console fonts."""
from hashlib import sha256
from pathlib import Path
import re
import struct

root = Path(__file__).resolve().parents[1] / "src" / "fonts"
# Glyph payloads from the original PSFs at 5ac3acd. The console files
# were removed from the working tree in 0.0.2.
fixtures = (
    ("8x16", (8, 16, 16), "36af8886f32a9dd3b8cb07ca2a6c3f19f47d4f7d4020151fc1e71e06b676b21f"),
    ("16x32", (16, 32, 64), "2027e98ab155a098fb090213f14caf0bf6305192c3ace1eb94c9857d57dd7236"),
)
for name, expected, fingerprint in fixtures:
    c = (root / f"kernos{name}.c").read_text()
    octets = bytes(int(match, 16) for match in re.findall(r"0x[0-9a-fA-F]{2}", c))
    assert len(octets) == 256 * expected[2] and sha256(octets).hexdigest() == fingerprint
    original = root / f"KernosTerminal{name}.psf"
    if original.exists():
        psf = original.read_bytes()
        if name == "8x16":
            assert psf[:3] == bytes.fromhex("36 04 00")
            dimensions, count, offset = (8, psf[3], psf[3]), 256, 4
        else:
            magic, version, offset, flags, count, length, height, width = struct.unpack_from("<8I", psf)
            assert (magic, version, offset, flags) == (0x864AB572, 0, 32, 0)
            dimensions = (width, height, length)
        assert dimensions == expected and count == 256 and psf[offset:] == octets
    print(f"Kernos {name}: verified 256 glyphs, {len(octets)} payload bytes")
