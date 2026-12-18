from pathlib import Path
import sys, os, torch, json, csv, hashlib
import numpy as np
from kapk_loader import load_esmc
from esm.sdk.api import ESMProtein

torch.set_num_threads(6)
torch.backends.cuda.matmul.allow_tf32 = False
torch.manual_seed(34)
m = load_esmc("6b", device="cpu").float().to("cuda").eval()
root = Path(os.environ["G"]).parent / "across/eco"
seq = json.loads((root / "inputs.json").read_text())
cache = {}
print(torch.cuda.get_device_name(), len(seq), flush=True)


def capture(k):
    def save(mod, args, out):
        assert not torch.is_autocast_enabled("cuda") and out[0].dtype == torch.float32
        cache[k] = (out[0] if isinstance(out, tuple) else out).detach()[0, 1:-1].float()

    return save


for k in (59,):
    m.transformer.blocks[k].register_forward_hook(capture(k))
emb = {k: [] for k in (59,)}
with torch.no_grad():
    for i, (tag, s) in enumerate(seq.items()):
        assert hashlib.sha256(s.encode()).hexdigest() == tag
        cache.clear()
        tokens = m.encode(ESMProtein(sequence=s)).sequence.unsqueeze(0)
        with torch.autocast(device_type="cuda", enabled=False):
            m(sequence_tokens=tokens)
        for k in emb:
            x = cache[k].cpu().numpy()
            assert x.shape == (len(s), 2560) and np.isfinite(x).all()
            emb[k].append(x)
        print(i + 1, tag[:9], flush=True)
np.savez(
    "hidden.npz",
    tags=np.array(list(seq)),
    lengths=np.array(list(map(len, seq.values()))),
    **{str(k): np.concatenate(v) for k, v in emb.items()}
)
