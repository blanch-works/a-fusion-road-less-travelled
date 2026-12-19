"""Portable privacy checks for the public site. Never echo a matched value."""
from html import unescape
import re
from urllib.parse import unquote
import zlib


GENERIC = {
    "path": r"(?<!\w)[a-z]:[\\/]|(?:/home/|/Users/)[\w.-]+/|[\\/]AppData[\\/]|\\\\[^\\\s]+\\",
    "email": r"(?<![a-z0-9._%+-])[a-z0-9._%+-]+@[a-z0-9-]+(?:\.[a-z0-9-]+)*\.[a-z]{2,}",
    "key": (r"-----BEGIN [A-Z0-9 ]*PRIVATE KEY-----|sk-[\w-]{16,}|gh[pousr]_\w{16,}|github_pat_"
            r"|AIza[\w-]{20,}|AKIA[A-Z0-9]{16}|xox[abpr]-|Bearer\s+[\w.+/=-]{20,}"),
    "secret": r"""(?:api_?key|secret|token|password)[\w"']*\s*[:=]\s*["'][^"'\r\n]{8,}["']""",
    "url": r"https?://[^\s<>]*[?&](?:token|key|sig|signature|access_token|auth|x-amz-signature|api_?key)=",
    "identifier": r"[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}",
}


def rules(root):
    path = root / "build/site_private_terms.txt"
    terms = []
    if path.exists():
        terms = [line.strip() for line in path.read_text(encoding="utf-8-sig").splitlines()
                 if line.strip()]
    patterns = {k: re.compile(v, re.I | re.ASCII) for k, v in GENERIC.items()}
    if terms:
        patterns["local"] = re.compile("|".join(map(re.escape, terms)), re.I)
    return patterns


def png_text(data):
    if data[:8] != bytes.fromhex('89504e470d0a1a0a'):
        raise ValueError('PNG signature')
    offset, lines, tags = 8, [], []
    while offset < len(data):
        size = int.from_bytes(data[offset:offset+4], 'big')
        tag = data[offset+4:offset+8]
        body = data[offset+8:offset+8+size]
        crc = data[offset+8+size:offset+12+size]
        if tag not in (b'IHDR', b'tEXt', b'pHYs', b'IDAT', b'IEND') or len(crc) != 4:
            raise ValueError('PNG chunk')
        if zlib.crc32(tag + body) != int.from_bytes(crc, 'big'):
            raise ValueError('PNG CRC')
        if tag == b'tEXt':
            lines.append(body.decode('latin1'))
        tags.append(tag)
        offset += 12 + size
    if (not tags or tags[0] != b'IHDR' or tags[-1] != b'IEND' or b'IDAT' not in tags
            or tags.count(b'IHDR') != 1 or tags.count(b'IEND') != 1):
        raise ValueError('PNG structure')
    return chr(10).join(lines)


def scan(files, patterns):
    for name, data in files.items():
        # Compressed pixel data is binary. Only allow known chunks and inspect
        # every text chunk, including its keyword and the value after the NUL.
        text = png_text(data) if name.endswith(".png") else data.decode()
        for value in dict.fromkeys((text, unquote(unescape(text)))):
            for key, pattern in patterns.items():
                match = pattern.search(value)
                if match:
                    line = value.count("\n", 0, match.start()) + 1
                    raise ValueError(f"{name}:{line}: privacy rule {key}")
