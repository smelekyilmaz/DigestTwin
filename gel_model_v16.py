"""DigestTwin V16.1: Residual U-Net++ (DigestTwin ekibi). Yalnızca tahmin; eğitim kodu yok."""
import hashlib
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as F
from torch import nn

SIZE, WIDTH, ESIK, QUANTILES = 1024, 64, 0.55, (0.1, 99.9)
SHA256 = "04cdff47c07fb474cd3ed73c44dc68775a5fc801fbfab10a6ff33c05e7006b21"
MODEL_PATH = Path(__file__).resolve().parent / "models" / "digesttwin_unetpp_v16_1.pt"


def conv(a, b, k=3, stride=1):
    return nn.Sequential(nn.Conv2d(a, b, k, stride, k // 2, bias=False), nn.GroupNorm(8, b))


class Residual(nn.Module):
    def __init__(self, a, b, stride=1):
        super().__init__()
        self.branch = nn.Sequential(conv(a, b, 3, stride), nn.ReLU(), conv(b, b))
        self.skip = conv(a, b, 1, stride) if a != b or stride != 1 else nn.Identity()

    def forward(self, x):
        return F.relu(self.skip(x) + self.branch(x))


class UNetPP(nn.Module):
    def __init__(self, w=WIDTH):
        super().__init__()
        self.stem = nn.Sequential(conv(1, w, 7, 2), nn.ReLU())
        self.layers = nn.ModuleList()
        a = w
        for b, n in zip([w, w * 2, w * 4, w * 8], [3, 4, 6, 3]):
            self.layers.append(nn.Sequential(
                nn.MaxPool2d(3, 2, 1) if a == b else nn.Identity(),
                Residual(a, b, 1 if a == b else 2),
                *[Residual(b, b) for _ in range(n - 1)]))
            a = b
        d = [max(8, w // 2), w, 2 * w, 4 * w, 8 * w]
        self.reduce = conv(w, d[0], 1)
        self.nodes = nn.ModuleDict()
        for j in range(1, 5):
            for i in range(5 - j):
                self.nodes[f"{i}_{j}"] = Residual(j * d[i] + d[i + 1], d[i])
        self.heads = nn.ModuleList(nn.Conv2d(d[0], 1, 1) for _ in range(4))

    def forward(self, x):
        z = self.stem(x)
        f = {(0, 0): self.reduce(z)}
        for i, layer in enumerate(self.layers, 1):
            z = layer(z)
            f[i, 0] = z
        for j in range(1, 5):
            for i in range(5 - j):
                up = F.interpolate(f[i + 1, j - 1], size=f[i, 0].shape[-2:],
                                   mode="bilinear", align_corners=False)
                f[i, j] = self.nodes[f"{i}_{j}"](torch.cat([f[i, k] for k in range(j)] + [up], 1))
        return F.interpolate(self.heads[3](f[0, 4]), size=x.shape[-2:],
                             mode="bilinear", align_corners=False)


def load_model(path=MODEL_PATH):
    path = Path(path)
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError(f"Model dosyası beklenen V16.1 dosyası değil: {path}")
    net = UNetPP()
    net.load_state_dict(torch.load(path, map_location="cpu", weights_only=True)["model"], strict=True)
    return net.eval()


def prepare_image(image):
    """Gri veya RGB dizi -> 0-1 float32. Uçtaki %0,1 pikseller kırpılır."""
    a = np.asarray(image).astype("float32")
    if a.ndim == 3:
        a = a[..., :3].mean(-1)
    lo, hi = np.percentile(a, QUANTILES)
    if hi <= lo:
        lo, hi = a.min(), a.max()
    if hi <= lo:
        return np.zeros_like(a)
    return np.clip((a - lo) / (hi - lo), 0, 1).astype("float32")


def _starts(n):
    return sorted(set(list(range(0, n - SIZE + 1, SIZE * 3 // 4)) + [n - SIZE]))


@torch.inference_mode()
def predict_probability(net, image, tta=True):
    """Ham (kontrastı değiştirilmemiş) görüntü -> aynı boyutta 0-1 olasılık haritası."""
    a = prepare_image(image)
    h, w = a.shape
    x = F.pad(torch.from_numpy(a)[None], (0, max(0, SIZE - w), 0, max(0, SIZE - h)))
    total, n = torch.zeros_like(x), torch.zeros_like(x)
    r = torch.hann_window(SIZE, periodic=False).clamp_min(0.1)
    weight = r[:, None] * r[None, :]
    for top in _starts(x.size(1)):
        for left in _starts(x.size(2)):
            sl = (slice(None), slice(top, top + SIZE), slice(left, left + SIZE))
            tile = x[sl][None]
            p = net(tile).sigmoid()
            if tta:
                p = (p + net(tile.flip(-1)).sigmoid().flip(-1)) / 2
            total[sl] += p[0] * weight
            n[sl] += weight
    return (total / n)[0, :h, :w].numpy()


def predict_mask(net, image, esik=ESIK, tta=True):
    return predict_probability(net, image, tta) >= esik
