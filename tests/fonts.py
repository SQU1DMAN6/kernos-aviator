"""Verify the C bitmap payloads against the original console fonts."""
from pathlib import Path
import re
import struct

root = Path(__file__).resolve().parents[1] / "src" / "fonts"
for name, expected in (("8x16", (8, 16, 16)), ("16x32", (16, 32, 64))):
    psf = (root / f"KernosTerminal{name}.psf").read_bytes()
    if name == "8x16":
        assert psf[:3] == bytes.fromhex("36 04 00")
        dimensions, count, offset = (8, psf[3], psf[3]), 256, 4
    else:
        magic, version, offset, flags, count, length, height, width = struct.unpack_from(
            "<8I", psf)
        assert (magic, version, offset, flags) == (0x864AB572, 0, 32, 0)
        dimensions = (width, height, length)
    assert dimensions == expected and count == 256
    c = (root / f"kernos{name}.c").read_text()
    octets = bytes(int(match, 16) for match in re.findall(r"0x[0-9a-fA-F]{2}", c))
    assert len(octets) == count * expected[2] and psf[offset:] == octets
    print(f"Kernos {name}: verified {count} glyphs, {len(octets)} payload bytes")
