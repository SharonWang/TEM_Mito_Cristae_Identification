#!/usr/bin/env python3
"""Prepare cristae annotation patches from saved, manually refined mitochondria.

Target: binary 2D cristae profile masks (0/1) within ONE chosen mitochondrion.
The TEM TIFF and target-mitochondrion mask become the two U-Net input channels.
No pretrained cristae predictions are treated as truth.
"""
from __future__ import annotations
import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import tifffile
from .cristae_common import (
    bbox_for_ids, gray_uint8, list_pairs, load_pair, make_preview, write_json,
)


def center_crop_start(center, side, total):
    """Find a centered crop origin that stays on the image axis.

    Args:
        center: Native pixel coordinate at the desired center.
        side: Crop size in pixels.
        total: Image-axis length in pixels.

    Returns:
        Zero-based origin of the crop.
    """
    if not 0 < side <= total:
        raise ValueError(f'Invalid crop side {side} for image axis of length {total}')
    return int(np.clip(int(center) - side // 2, 0, total - side))


def read_sample_map(path):
    """Read biological sample IDs for splitting.

    Args:
        path: Group/image/sample_id CSV path or None.

    Returns:
        Mapping from (group, relative image path or name) to sample ID.
    """
    if not path: return {}
    out={}
    with Path(path).open(newline='',encoding='utf-8-sig') as f:
        reader=csv.DictReader(f)
        if not reader.fieldnames or not {'group','image','sample_id'}.issubset(reader.fieldnames):
            raise ValueError('Sample map must have group,image,sample_id columns')
        for r in reader:
            key=(r['group'].strip(),r['image'].strip().replace(chr(92), '/'))
            if not all(key) or not r['sample_id'].strip(): raise ValueError(f'Blank sample_id: {key}')
            if key in out: raise ValueError(f'Duplicate sample mapping: {key}')
            out[key]=r['sample_id'].strip()
    return out


def parser():
    """Return the argument parser for annotation patch preparation."""
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--source',nargs=3,action='append',metavar=('GROUP','TEM_IMAGES','MITO_RESULTS'),required=True)
    p.add_argument('--workspace',type=Path,required=True)
    p.add_argument('--per-image',type=int,default=8)
    p.add_argument('--patch-size',type=int,default=512)
    p.add_argument('--downsampling',type=int,default=1,help='Must equal 1: native pixels are critical for cristae')
    p.add_argument('--min-mito-px',type=int,default=100)
    p.add_argument('--val-fraction',type=float,default=.2)
    p.add_argument('--seed',type=int,default=2026)
    p.add_argument('--sample-map',type=Path,help='Optional CSV: group,image,sample_id. Required for defensible mouse-level split.')
    return p


def main(argv=None):
    """Run patch preparation from command arguments.

    Args:
        argv: Command arguments or None to use process arguments.

    Returns:
        0 on success; invalid setup raises an exception.
    """
    prepare_patches(parser().parse_args(argv))
    return 0


def prepare_patches(a):
    """Sample native-resolution annotation crops from refined mitochondrial masks.

    Args:
        a: Parsed source, workspace, crop, sampling, split, and seed options from parser().

    Returns:
        Manifest rows. Writes original, parent mask, blank cristae mask and preview files. Raises if either split lacks eligible patches.
    """
    if a.downsampling!=1: raise ValueError('This two-channel version requires --downsampling 1 (native-resolution TEM).')
    if a.patch_size<128 or a.patch_size%16: raise ValueError('patch-size must be >=128 and divisible by 16')
    if a.per_image<1 or a.min_mito_px<1 or not (0<a.val_fraction<1): raise ValueError('Invalid sampling arguments')
    if a.workspace.exists() and any(a.workspace.iterdir()):
        raise ValueError(f'Workspace is not empty: {a.workspace} (annotations may exist; use a NEW workspace).')
    sample_map=read_sample_map(a.sample_map)
    sources = []
    seen_groups = set()
    for group, images, masks in a.source:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', group) or group.casefold() in seen_groups:
            raise ValueError(f'Invalid or duplicate group name: {group!r}')
        seen_groups.add(group.casefold())
        pairs = list_pairs(Path(images), Path(masks), only_13500=True)
        names = Counter(image.name for image, _, _ in pairs)
        for image, mask, stem in pairs:
            relative = image.relative_to(images).as_posix()
            if a.sample_map:
                sid = sample_map.get((group, relative))
                if sid is None and names[image.name] == 1:
                    sid = sample_map.get((group, image.name))
                if sid is None:
                    raise ValueError(f'No unambiguous sample mapping for {group},{relative}')
            else:
                sid = f'IMAGE__{group}__{stem}'
            sources.append(dict(group=group, image=image, mask=mask, stem=stem,
                                image_key=relative, sample_id=sid))
    if len(sources) < 2:
        raise ValueError('Need at least two original images')
    if len({s['image'].resolve() for s in sources}) != len(sources):
        raise ValueError('Duplicate images among --source inputs')

    # Split by sample_id, never by patch. Stratify by group when independent mice allow it.
    rng=np.random.default_rng(a.seed)
    sample_groups=defaultdict(set)
    for s in sources: sample_groups[s['sample_id']].add(s['group'])
    sids=sorted(sample_groups)
    val_ids=set()
    groups=sorted({s['group'] for s in sources})
    for g in groups:
        candidates=[sid for sid in sids if sample_groups[sid]=={g}]
        if len(candidates)>=2:
            count=min(len(candidates)-1,max(1,round(a.val_fraction*len(candidates))))
            val_ids.update(rng.choice(candidates,size=count,replace=False).tolist())
    if not val_ids:
        if len(sids)<2: raise ValueError('Need >=2 distinct sample_id values for training and validation')
        count=min(len(sids)-1,max(1,round(a.val_fraction*len(sids))))
        val_ids.update(rng.choice(sids,size=count,replace=False).tolist())
    if len(val_ids)==len(sids): raise RuntimeError('All samples assigned to validation')

    for sub in ['patches/images','patches/mito','patches/masks','previews']:
        (a.workspace/sub).mkdir(parents=True,exist_ok=True)
    manifest=[]
    for index,s in enumerate(sources):
        raw,inst=load_pair(s['image'],s['mask'])
        gray=gray_uint8(raw)
        h,w=gray.shape
        side=a.patch_size
        if min(h,w)<side:
            print(f'SKIP {s["image"]}: image smaller than {side}×{side}')
            continue
        ids=list(bbox_for_ids(inst,a.min_mito_px))
        if not ids:
            print(f'SKIP {s["image"]}: no mitochondria meeting minimum area')
            continue
        rng.shuffle(ids)
        selected=ids[:a.per_image] # No repeated mitochondria within an image.
        for pidx,(mid,(y0,y1,x0,x1),area) in enumerate(selected):
            # Select a real mitochondrial pixel near its bounding-box center.
            center_y,center_x=(y0+y1)//2,(x0+x1)//2
            local=np.argwhere(inst[y0:y1,x0:x1]==mid)
            k=int(np.argmin((local[:,0]+y0-center_y)**2+(local[:,1]+x0-center_x)**2))
            cy,cx=local[k,0]+y0,local[k,1]+x0
            top=center_crop_start(cy,side,h)
            left=center_crop_start(cx,side,w)
            crop=gray[top:top+side,left:left+side]
            target=(inst[top:top+side,left:left+side]==mid).astype(np.uint8)
            assert target.sum()>0
            # Distinguish same filename from different groups.
            ident=f'{s["group"]}_{index:04d}_{s["stem"][:55]}_m{mid}_p{pidx:02d}'
            tifffile.imwrite(a.workspace/'patches/images'/f'{ident}.tif',crop,compression='zlib')
            tifffile.imwrite(a.workspace/'patches/mito'/f'{ident}.tif',target,compression='zlib')
            tifffile.imwrite(a.workspace/'patches/masks'/f'{ident}.tif',np.zeros_like(target),compression='zlib')
            make_preview(crop,target).save(a.workspace/'previews'/f'{ident}.png')
            manifest.append(dict(id=ident,group=s['group'],image=s['image_key'],
                                 safe_stem=s['stem'],source=str(s['image']),source_mask=str(s['mask']),
                                 sample_id=s['sample_id'],split='val' if s['sample_id'] in val_ids else 'train',
                                 split_unit='sample' if a.sample_map else 'image',
                                 mito_id=mid,mito_area_full_px=area,patch_mito_px=int(target.sum()),
                                 x=left,y=top,patch_size=side,status='unreviewed'))
        print(f'{s["group"]}: {s["image"].name}: prepared {len(selected)} patches')
    if {row['split'] for row in manifest} != {'train', 'val'}:
        raise RuntimeError('Eligible patches are needed in both training and validation; use a new workspace and check image sizes and masks')
    write_json(a.workspace/'manifest.json',manifest)
    (a.workspace/'SPLIT_WARNING.txt').write_text(
        'Sample-level split using --sample-map\n' if a.sample_map else
        'EXPLORATORY IMAGE-LEVEL SPLIT ONLY. Supply --sample-map group,image,sample_id '
        'and regenerate a new workspace BEFORE publication, to avoid biological sample leakage.\n',encoding='utf-8')
    print(f'Prepared {len(manifest)} blank cristae annotations; '+
          f'{sum(v["split"]=="train" for v in manifest)} train, '+
          f'{sum(v["split"]=="val" for v in manifest)} validation.')
    print('Annotate ONLY cristae profiles within the YELLOW mitochondrion outline. No annotations exist yet.')
    return manifest

if __name__ == '__main__':
    raise SystemExit(main())
