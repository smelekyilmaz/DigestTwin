"""DigestTwin - kendi eğittiğimiz U-Net (v2) ile jel bant segmentasyonu."""
import os
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from PIL import Image

MODEL_PATH = os.path.join(os.path.dirname(__file__), 'models', 'digesttwin_unet_v2.pt')
ESIK = 0.5
device = 'cuda' if torch.cuda.is_available() else 'cpu'


class DoubleConv(nn.Module):
    def __init__(self, i, o):
        super().__init__()
        self.net = nn.Sequential(
            nn.Conv2d(i, o, 3, padding=1, bias=False), nn.BatchNorm2d(o), nn.ReLU(inplace=True),
            nn.Conv2d(o, o, 3, padding=1, bias=False), nn.BatchNorm2d(o), nn.ReLU(inplace=True))

    def forward(self, x):
        return self.net(x)


class UNet(nn.Module):
    def __init__(self, c=32):
        super().__init__()
        self.d1, self.d2 = DoubleConv(1, c), DoubleConv(c, 2 * c)
        self.d3, self.d4 = DoubleConv(2 * c, 4 * c), DoubleConv(4 * c, 8 * c)
        self.bott = DoubleConv(8 * c, 16 * c)
        self.u4, self.c4 = nn.ConvTranspose2d(16 * c, 8 * c, 2, 2), DoubleConv(16 * c, 8 * c)
        self.u3, self.c3 = nn.ConvTranspose2d(8 * c, 4 * c, 2, 2), DoubleConv(8 * c, 4 * c)
        self.u2, self.c2 = nn.ConvTranspose2d(4 * c, 2 * c, 2, 2), DoubleConv(4 * c, 2 * c)
        self.u1, self.c1 = nn.ConvTranspose2d(2 * c, c, 2, 2), DoubleConv(2 * c, c)
        self.out = nn.Conv2d(c, 1, 1)

    def forward(self, x):
        x1 = self.d1(x)
        x2 = self.d2(F.max_pool2d(x1, 2))
        x3 = self.d3(F.max_pool2d(x2, 2))
        x4 = self.d4(F.max_pool2d(x3, 2))
        b = self.bott(F.max_pool2d(x4, 2))
        y = self.c4(torch.cat([self.u4(b), x4], 1))
        y = self.c3(torch.cat([self.u3(y), x3], 1))
        y = self.c2(torch.cat([self.u2(y), x2], 1))
        y = self.c1(torch.cat([self.u1(y), x1], 1))
        return self.out(y)


_model = None

def load_model():
    global _model
    if _model is None:
        _model = UNet().to(device)
        _model.load_state_dict(torch.load(MODEL_PATH, map_location=device))
        _model.eval()
    return _model


def prepare_image(image):
    """Dosya yolu, PIL görüntüsü veya numpy dizisi alır; griye çevirip
    görüntünün kendi min-max değerine göre 0-1 aralığına ölçekler (eğitimdeki gibi)."""
    if isinstance(image, (str, os.PathLike)):
        image = Image.open(image)
    a = np.array(image).astype(np.float32)
    if a.ndim == 3:
        a = a[..., :3].mean(-1)
    lo, hi = a.min(), a.max()
    return (a - lo) / (hi - lo) if hi > lo else np.zeros_like(a)


@torch.no_grad()
def predict_probability(image, tta=True):
    """Her piksel için bant olma olasılığı (0-1). TTA: 4 yönde tahmin, ortalama."""
    model = load_model()
    img = prepare_image(image)
    h, w = img.shape
    ph, pw = (16 - h % 16) % 16, (16 - w % 16) % 16
    x = F.pad(torch.from_numpy(img)[None, None].to(device), (0, pw, 0, ph))
    yonler = [[], [3], [2], [2, 3]] if tta else [[]]
    toplam = 0
    for dims in yonler:
        xi = torch.flip(x, dims) if dims else x
        p = torch.sigmoid(model(xi))
        toplam = toplam + (torch.flip(p, dims) if dims else p)
    return (toplam / len(yonler))[0, 0, :h, :w].cpu().numpy()


def predict_mask(image, tta=True):
    """Bant maskesi: 1 = bant, 0 = arka plan (uint8)."""
    return (predict_probability(image, tta) > ESIK).astype(np.uint8)


if __name__ == '__main__':
    import sys, time
    t0 = time.time()
    m = predict_mask(sys.argv[1])
    print(f'Maske boyutu: {m.shape} | bant pikseli oranı: %{m.mean() * 100:.1f} '
          f'| süre: {time.time() - t0:.1f} sn')
    Image.fromarray(m * 255).save('test_maske.png')
    print('Maske test_maske.png olarak kaydedildi.')
