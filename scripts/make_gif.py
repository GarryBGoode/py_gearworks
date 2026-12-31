"""Combine numbered PNG frames (bevelgears_00.png, bevelgears_01.png, ...) into a
looping GIF, keeping the transparent background.

Usage: python scripts/make_gif.py [--prefix bevelgears] [--fps 25] [--out file.gif]
"""

import argparse
import re
from pathlib import Path

from PIL import Image

SCRIPT_DIR = Path(__file__).resolve().parent
TRANSPARENT = 255  # palette index reserved for transparent pixels


def find_frames(folder: Path, prefix: str) -> list[Path]:
    """Paths of the `<prefix>_<number>.png` files, in numeric order."""
    pattern = re.compile(re.escape(prefix) + r"_(\d+)\.png")
    matches = [(pattern.fullmatch(path.name), path) for path in folder.iterdir()]
    return [
        path
        for _, path in sorted((int(match[1]), path) for match, path in matches if match)
    ]


def load_frame(path: Path) -> tuple[Image.Image, Image.Image]:
    """Load an image as its RGB colors and a mask of its transparent pixels.

    GIF pixels are either opaque or fully transparent, so alpha is cut at 50%.
    """
    with Image.open(path) as image:
        rgba = image.convert("RGBA")
    mask = rgba.getchannel("A").point(lambda alpha: 255 if alpha < 128 else 0)
    return rgba.convert("RGB"), mask


def make_palette(image: Image.Image) -> Image.Image:
    """Palette of the image's colors that leaves the TRANSPARENT index unused."""
    colors = image.quantize(colors=TRANSPARENT).getpalette()[: 3 * TRANSPARENT]
    # Pad with the first color: a new color there could be matched by a pixel.
    colors += colors[:3] * (256 - len(colors) // 3)
    palette = Image.new("P", (1, 1))
    palette.putpalette(colors)
    return palette


def index_frame(
    image: Image.Image, mask: Image.Image, palette: Image.Image
) -> Image.Image:
    """Convert a frame to palette colors, with the masked pixels transparent."""
    # No dithering, so that colors don't flicker between frames.
    indexed = image.quantize(palette=palette, dither=Image.Dither.NONE)
    indexed.paste(TRANSPARENT, mask=mask)
    return indexed


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--dir", type=Path, default=SCRIPT_DIR, help="frame folder")
    parser.add_argument("--prefix", default="bevelgears", help="frame name prefix")
    parser.add_argument("--fps", type=float, default=25, help="frames per second")
    parser.add_argument(
        "--out", type=Path, help="output file (default: <dir>/<prefix>.gif)"
    )
    args = parser.parse_args()
    if args.fps <= 0:
        parser.error("--fps must be positive")

    paths = find_frames(args.dir, args.prefix)
    if not paths:
        parser.error(f"no {args.prefix}_<number>.png files in {args.dir}")
    frames = [load_frame(path) for path in paths]

    # One palette for all frames, so that colors don't flicker.
    palette = make_palette(frames[0][0])
    frames = [index_frame(image, mask, palette) for image, mask in frames]

    # GIF stores delays in 1/100 s; most viewers slow down delays below 2/100 s.
    duration = max(20, round(100 / args.fps) * 10)
    out = args.out or args.dir / f"{args.prefix}.gif"
    frames[0].save(
        out,
        save_all=True,
        append_images=frames[1:],
        duration=duration,
        loop=0,
        transparency=TRANSPARENT,
        disposal=2,  # clear each frame, or it shows through the next one
    )
    print(
        f"{out}: {len(frames)} frames, {duration} ms each, "
        f"{out.stat().st_size / 1e6:.1f} MB"
    )


if __name__ == "__main__":
    main()
