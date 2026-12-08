#!/usr/bin/env python3
"""Train/evaluate a 2-input 2D U-Net for binary cristae profiles within mitochondria.

Input channels: native TEM uint8 intensity + selected mitochondrial binary mask.
Ground truth: manually reviewed binary cristae mask. No PanopticDeepLab weights.
"""
from __future__ import annotations
import argparse
import csv
import json
import random
from pathlib import Path
import numpy as np
import tifffile
from .cristae_unet import model_class


class Dataset:
    def __init__(self,root,split,augment=False):
        """Index exported TIFF triplets for one split.

        Args:
            root: Exported dataset directory.
            split: train or val directory name.
            augment: Apply random training augmentation when True.

        Returns:
            None. Stores the triplet paths.
        """
        self.root=Path(root);self.split=split;self.augment=augment
        self.triplets=[]
        for f in sorted((self.root/split).glob('*/images/*.tif')):
            mito=f.parent.parent/'mito'/f.name
            mask=f.parent.parent/'masks'/f.name
            if not (mito.is_file() and mask.is_file()):
                raise FileNotFoundError(f'Incomplete training triplet: {f}')
            self.triplets.append((f,mito,mask))
        if not self.triplets:
            raise ValueError(f'No reviewed patch triplets at {self.root / split}')
    def __len__(self):
        """Return the number of patch triplets in this split."""
        return len(self.triplets)
    def __getitem__(self,index):
        """Read a triplet and convert it to tensors.

        Args:
            index: Zero-based patch index.

        Returns:
            Tuple of two-channel float32 inputs plus single-channel binary targets and parent ROI.
        """
        import torch
        f,mf,cf=self.triplets[index]
        img=tifffile.imread(f)
        mit=(tifffile.imread(mf)>0).astype('uint8')
        cr=(tifffile.imread(cf)>0).astype('uint8')
        if img.dtype!=np.uint8 or img.ndim!=2 or mit.shape!=img.shape or cr.shape!=img.shape:
            raise ValueError(f'Bad training inputs at {f}')
        if np.any(cr & ~mit):raise ValueError(f'Cristae pixels outside mito: {f}')
        if any(int(z)%8 for z in img.shape):raise ValueError(f'Patch shape must be divisible by 8: {f}')
        if self.augment:
            k=random.randrange(4)
            img=np.rot90(img,k);mit=np.rot90(mit,k);cr=np.rot90(cr,k)
            if random.random()<.5:img=img[:,::-1];mit=mit[:,::-1];cr=cr[:,::-1]
            if random.random()<.5:img=img[::-1];mit=mit[::-1];cr=cr[::-1]
        intensity=img.astype(np.float32)/255.
        if self.augment:
            intensity=np.clip(intensity*random.uniform(.88,1.12)+random.uniform(-.04,.04),0,1)
        x=np.stack([intensity,mit.astype(np.float32)],axis=0).copy()
        y=cr.astype(np.float32)[None].copy()
        valid=mit.astype(np.float32)[None].copy()
        return torch.from_numpy(x),torch.from_numpy(y),torch.from_numpy(valid)


def masked_loss(logits,gt,valid,pos_weight=3.):
    """Compute weighted BCE and Dice restricted to the parent ROI.

    Args:
        logits: Model logits in NCHW layout.
        gt: Binary target tensor matching logits.
        valid: Parent ROI tensor aligned with gt.
        pos_weight: BCE foreground multiplier, default 3.

    Returns:
        Scalar differentiable loss tensor.
    """
    import torch
    import torch.nn.functional as F
    bce=F.binary_cross_entropy_with_logits(logits,gt,reduction='none')
    w=1+(pos_weight-1)*gt
    bce=(bce*w*valid).sum()/valid.sum().clamp_min(1)
    probs=torch.sigmoid(logits)*valid
    true=gt*valid
    intersection=(probs*true).sum((1,2,3))
    denom=(probs+true).sum((1,2,3))
    dice=1-(2*intersection+1)/(denom+1)
    return bce+dice.mean()


def score(model,loader,device,threshold=.5):
    """Evaluate a model on a validation loader.

    Args:
        model: Binary cristae U-Net.
        loader: Batches of input, annotation and parent ROI tensors.
        device: Torch device.
        threshold: Sigmoid probability cutoff, default 0.5.

    Returns:
        Mean batch loss and per-patch Dice, IoU, occupancy error and foreground counts.
    """
    import torch
    model.eval()
    entries=[]
    losses=[]
    with torch.inference_mode():
        for x,y,valid in loader:
            x,y,valid=x.to(device),y.to(device),valid.to(device)
            logits=model(x)
            losses.append(float(masked_loss(logits,y,valid).item()))
            p=(torch.sigmoid(logits)>=threshold)&(valid>0)
            t=(y>0)&(valid>0)
            for i in range(x.shape[0]):
                pp=p[i].cpu().numpy()[0]
                tt=t[i].cpu().numpy()[0]
                inter=np.count_nonzero(pp&tt)
                union=np.count_nonzero(pp|tt)
                npred=np.count_nonzero(pp);ntrue=np.count_nonzero(tt)
                # No true positives and no predicted positives counts as perfect empty patch.
                entries.append(dict(dice=(2*inter/(npred+ntrue) if npred+ntrue else 1.),
                                    iou=(inter/union if union else 1.),
                                    abs_occupancy_error=abs(npred-ntrue)/max(1,np.count_nonzero(valid[i].cpu().numpy())),
                                    foreground_true=ntrue,foreground_pred=npred))
    return np.mean(losses),entries


def check_metadata(data_dir,allow_image_split):
    """Check that biological sample IDs do not cross splits.

    Args:
        data_dir: Exported dataset directory holding metadata.csv.
        allow_image_split: Permit exploratory image-only validation when True.

    Returns:
        List of metadata rows. Invalid or overlapping train/validation IDs raise.
    """
    p=Path(data_dir)/'metadata.csv'
    if not p.is_file(): raise FileNotFoundError('Missing metadata.csv from annotation export')
    with p.open(newline='',encoding='utf-8') as f: rows=list(csv.DictReader(f))
    if not rows:raise ValueError('Empty dataset metadata')
    split_units={r['split_unit'] for r in rows}
    if split_units!={'sample'} and not allow_image_split:
        raise RuntimeError('Data split is not based on biological samples. Regenerate patches with '
                           '--sample-map group,image,sample_id, or use --allow-image-split for exploratory testing ONLY.')
    tr={r['sample_id'] for r in rows if r['split']=='train'}
    va={r['sample_id'] for r in rows if r['split']=='val'}
    if not tr or not va or tr&va:raise ValueError(f'Invalid train/val sample split; overlap={tr&va}')
    return rows


def parser():
    """Return the argument parser for binary cristae U-Net training."""
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--data',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--epochs',type=int,default=50)
    p.add_argument('--batch-size',type=int,default=2)
    p.add_argument('--base-width',type=int,default=16,choices=[8,16,24,32])
    p.add_argument('--lr',type=float,default=3e-4)
    p.add_argument('--patience',type=int,default=12)
    p.add_argument('--device',choices=['auto','cuda','cpu'],default='auto')
    p.add_argument('--seed',type=int,default=2026)
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--num-workers',type=int,default=0)
    p.add_argument('--allow-image-split',action='store_true',help='Pilot ONLY; do not claim mouse-independent validation')
    return p


def main(argv=None):
    """Train the U-Net from command arguments.

    Args:
        argv: Argument strings or None for process arguments.

    Returns:
        0 on successful completion.
    """
    train_model(parser().parse_args(argv))
    return 0


def train_model(a):
    """Train a U-Net and choose its threshold on validation patches.

    Args:
        a: Parsed data, output, architecture, training and split settings from parser().

    Returns:
        Path to the best checkpoint. Writes training history, validation threshold sweep, and model info.
    """
    if min(a.epochs, a.batch_size, a.patience, a.threads) < 1 or a.num_workers < 0 or not np.isfinite(a.lr) or a.lr <= 0:
        raise ValueError('Invalid training parameters')
    if a.out.exists() and any(a.out.iterdir()):
        raise ValueError('Output directory is not empty; use a new model version')
    rows=check_metadata(a.data,a.allow_image_split)
    import torch
    from torch.utils.data import DataLoader
    torch.set_num_threads(a.threads)
    random.seed(a.seed);np.random.seed(a.seed);torch.manual_seed(a.seed)
    if torch.cuda.is_available(): torch.cuda.manual_seed_all(a.seed)
    device='cuda' if a.device=='auto' and torch.cuda.is_available() else ('cpu' if a.device=='auto' else a.device)
    if device=='cuda' and not torch.cuda.is_available():raise RuntimeError('CUDA requested but unavailable')
    train=Dataset(a.data,'train',augment=True);val=Dataset(a.data,'val',augment=False)
    expected = {(r['split'], r['group'], r['id']) for r in rows}
    actual = {(dataset.split, f.parent.parent.name, f.stem)
              for dataset in (train, val) for f, _, _ in dataset.triplets}
    if expected != actual or len(expected) != len(rows):
        raise ValueError('Training triplets and metadata must contain identical unique records')
    train_loader=DataLoader(train,batch_size=a.batch_size,shuffle=True,num_workers=a.num_workers)
    val_loader=DataLoader(val,batch_size=a.batch_size,shuffle=False,num_workers=a.num_workers)
    Model=model_class();model=Model(a.base_width).to(device)
    opt=torch.optim.AdamW(model.parameters(),lr=a.lr,weight_decay=1e-4)
    a.out.mkdir(parents=True,exist_ok=True)
    history=[];best=float('inf');bad=0
    print(f'Device={device}, train={len(train)}, validation={len(val)}, model base={a.base_width}',flush=True)
    for ep in range(1,a.epochs+1):
        model.train();batch_losses=[]
        for x,y,valid in train_loader:
            x,y,valid=x.to(device),y.to(device),valid.to(device)
            opt.zero_grad(set_to_none=True)
            loss=masked_loss(model(x),y,valid)
            loss.backward()
            opt.step();batch_losses.append(float(loss.item()))
        vloss,items=score(model,val_loader,device,threshold=.5)
        mdice=float(np.mean([e['dice'] for e in items]))
        miou=float(np.mean([e['iou'] for e in items]))
        history.append(dict(epoch=ep,train_loss=float(np.mean(batch_losses)),val_loss=vloss,
                            val_dice=mdice,val_iou=miou))
        print(f'Epoch {ep:03d}: train={history[-1]["train_loss"]:.4f} val={vloss:.4f} '
              f'valDice={mdice:.4f} valIoU={miou:.4f}',flush=True)
        if vloss<best-1e-4:
            best=vloss;bad=0
            torch.save(dict(state_dict=model.state_dict(),base_width=a.base_width,
                            model='2channel_binary_cristae_unet_v1',threshold=.5,epoch=ep,
                            normalization='uint8_TEM_per_image_percentiles_0.5_99.5_except_uint8_unchanged',
                            input_channels=['TEM_gray_normalized','target_mito_binary']),
                       a.out/'best_cristae_unet.pt')
        else:
            bad+=1
            if bad>=a.patience:
                print(f'Early stopped after {bad} epochs without improvement');break
    with (a.out/'history.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(history[0]));wr.writeheader();wr.writerows(history)
    # Threshold tuning on validation only; report, do not optimize using final held-out test images.
    checkpoint=torch.load(a.out/'best_cristae_unet.pt',map_location=device,weights_only=True)
    model.load_state_dict(checkpoint['state_dict'])
    threshold_rows=[]
    for t in [.30,.40,.50,.60,.70]:
        vl,entries=score(model,val_loader,device,threshold=t)
        threshold_rows.append(dict(threshold=t,mean_dice=float(np.mean([v['dice'] for v in entries])),
                                   mean_iou=float(np.mean([v['iou'] for v in entries])),
                                   mean_abs_occupancy_error=float(np.mean([v['abs_occupancy_error'] for v in entries]))))
    selected=max(threshold_rows,key=lambda r:r['mean_dice'])
    checkpoint['threshold']=float(selected['threshold'])
    torch.save(checkpoint,a.out/'best_cristae_unet.pt')
    with (a.out/'validation_threshold_sweep.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(threshold_rows[0]));wr.writeheader();wr.writerows(threshold_rows)
    (a.out/'model_info.json').write_text(json.dumps(dict(n_train=len(train),n_val=len(val),
                             split_unit=sorted({r['split_unit'] for r in rows}),
                             train_samples=sorted({r['sample_id'] for r in rows if r['split']=='train'}),
                             val_samples=sorted({r['sample_id'] for r in rows if r['split']=='val'}),
                             checkpoint=str(a.out/'best_cristae_unet.pt'),
                             threshold=selected,training_data=str(a.data)),indent=2),encoding='utf-8')
    print(f'Best model: {a.out/"best_cristae_unet.pt"}; validation-selected threshold={selected["threshold"]}',flush=True)

    return a.out / 'best_cristae_unet.pt'


if __name__ == '__main__':
    raise SystemExit(main())
