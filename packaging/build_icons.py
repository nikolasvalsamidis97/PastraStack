"""Convert the approved RGBA artwork to platform icons and the lightweight splash."""
from pathlib import Path
from PIL import Image


def main():
    root = Path(__file__).resolve().parents[1]
    artwork = root/'packaging/artwork'
    with Image.open(artwork/'icon-source.png') as source:
        image = source.convert('RGBA')
        image = image.resize((1024, 1024), Image.Resampling.LANCZOS)
        image.save(artwork/'PastraStack.icns', format='ICNS')
        image.save(artwork/'PastraStack.ico', format='ICO',
                   sizes=[(n,n) for n in (16,24,32,48,64,128,256)])
        assets = root/'src/pastrastack/assets'
        assets.mkdir(exist_ok=True)
        image.resize((256,256), Image.Resampling.LANCZOS).save(assets/'icon.png')


if __name__ == '__main__':
    main()
