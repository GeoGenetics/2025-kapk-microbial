"""ESM-C 6B, FP32. Save per-residue sparse projections and paired distances."""

from pathlib import Path
import torch, numpy as np, sys, json, hashlib, importlib.util, csv
from kapk_loader import load_esmc
from esm.sdk.api import ESMProtein
from safetensors.torch import load_file

if not __debug__:
    raise ValueError("Run without -O")
torch.set_num_threads(6)
torch.backends.cuda.matmul.allow_tf32 = False
torch.manual_seed(34)
source, atlas = map(Path, sys.argv[1:3])
assert (
    hashlib.sha256(source.read_bytes()).hexdigest()
    == "b48e0b6ceea24dc6735364bfd60c87f7147f54da3634de595404891674740505"
)
assert (
    hashlib.sha256(atlas.read_bytes()).hexdigest()
    == "ddc1417b42cffe2d7fc2ec31783a04ac88800e6a8f8c8542f1f92d8f4f16094c"
)
spec = importlib.util.spec_from_file_location("reference_sae", source)
mod = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = mod
spec.loader.exec_module(mod)
sae = mod.EsmcSaeLayer(mod.EsmcSaeParams(codebook_dim=16384, layer=60))
sae.load_state_dict(load_file(str(atlas)), strict=True)
sae = sae.float().cuda().eval()
m = load_esmc("6b", device="cpu").float().to("cuda").eval()


def capture(mod, args):
    assert not torch.is_autocast_enabled("cuda") and args[0].dtype == torch.float32
    cache.append(args[0][0, 1:-1].detach().clone())


m.transformer.blocks[60].register_forward_pre_hook(capture)
seq = json.loads(Path("sequences.json").read_text())
pairs = list(csv.DictReader(open("pairs.tsv"), delimiter="\t"))
print(torch.cuda.get_device_name(), len(seq), flush=True)
xs = {}
ids = []
vals = []
cache = []
with torch.inference_mode(), torch.autocast(device_type="cuda", enabled=False):
    for i, (tag, s) in enumerate(seq.items()):
        assert hashlib.sha256(s.encode()).hexdigest() == tag
        tokens = m.encode(ESMProtein(sequence=s)).sequence.unsqueeze(0)
        assert (
            len(tokens[0]) == len(s) + 2
            and m.tokenizer.decode(tokens[0, 1:-1].tolist()).replace(" ", "") == s
        )
        cache.clear()
        m(sequence_tokens=tokens)
        assert len(cache) == 1 and cache[0].shape == (len(s), 2560)
        x = cache[0]
        assert torch.isfinite(x).all()
        xs[tag] = x.cpu().numpy()
        y = sae(x).feature_magnitudes
        v, k = y.topk(64, dim=-1)
        assert torch.isfinite(y).all() and (y > 0).sum(1).max() <= 64
        vals.append(v.cpu().numpy())
        ids.append(k.short().cpu().numpy())
        if i % 50 == 0:
            print(i + 1, flush=True)
dist = []
focus = []
for p in pairs:
    a, b = xs[p["a"]], xs[p["b"]]
    d = b - a
    dist.append(np.linalg.norm(d, axis=1))
    focus.append([a[int(p["offset"]) - 1], b[int(p["offset"]) - 1]])
np.savez(
    "states.npz",
    tags=list(seq),
    lengths=[len(s) for s in seq.values()],
    indices=np.concatenate(ids),
    values=np.concatenate(vals),
    distance=np.concatenate(dist),
    focal=np.array(focus),
)
print("done", len(pairs))
