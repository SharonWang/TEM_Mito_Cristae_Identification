#!/usr/bin/env python3
"""Apply the new binary cristae U-Net within saved manually refined mitochondria.

Targets ONLY 13500x original TEM files. Each target mito is tiled at native pixels,
with channel 1=TEM and channel 2=binary parent-mito ROI. No MitoNet inference.
"""
from __future__ import annotations
import argparse
import csv
import traceback
import re
from collections import Counter
from pathlib import Path
import numpy as np
import tifffile
from PIL import Image
from .cristae_common import (list_pairs,load_pair,gray_uint8,bbox_for_ids,
                            load_pixel_sizes,filtered_components,skeleton_length_px,make_preview,write_json)
from .cristae_unet import model_class


def starts_for_bbox(begin,end,limit,patch,stride):
    """Choose sorted tile offsets covering a bounding interval.

    Args:
        begin, end: Native start and exclusive end of the interval.
        limit: Total image-axis length in pixels.
        patch: Tile size in pixels.
        stride: Spacing between tiles in pixels.

    Returns:
        List of native tile origins along the axis.
    """
    if limit<=patch:return [0]
    l=int(np.clip(begin-64,0,limit-patch))
    r=int(np.clip(end+64-patch,0,limit-patch))
    if l>=r:
        return [int(np.clip((begin+end)//2-patch//2,0,limit-patch))]
    starts=list(range(l,r+1,stride))
    if starts[-1]!=r:starts.append(r)
    return starts


def predict_one_mito(model,device,gray,inst,mid,box,patch,stride):
    """Infer binary crista probability for one mitochondrial ROI.

    Args:
        model: Evaluation-mode U-Net returning logits.
        device: Torch device for the input tensors.
        gray: Full-resolution uint8 TEM image.
        inst: Aligned integer mitochondrial label array.
        mid: Parent mitochondrial instance ID.
        box: Native (y0, y1, x0, x1) bounds with exclusive upper ends.
        patch: Square tile size in pixels.
        stride: Tile spacing in pixels, no larger than patch.

    Returns:
        Float32 probability and boolean parent ROI arrays cropped to box.
    """
    import torch
    y0,y1,x0,x1=box;h,w=gray.shape
    ys=starts_for_bbox(y0,y1,h,patch,stride)
    xs=starts_for_bbox(x0,x1,w,patch,stride)
    ymin=min(ys);ymax=max(ys)+patch;xmin=min(xs);xmax=max(xs)+patch
    # Support images smaller than a patch with reflected/edge-padded input; no global resizing.
    hh=ymax-ymin;ww=xmax-xmin
    accum=np.zeros((hh,ww),dtype=np.float32)
    counts=np.zeros((hh,ww),dtype=np.uint32)
    for ty in ys:
        for tx in xs:
            tile=gray[ty:min(ty+patch,h),tx:min(tx+patch,w)]
            mask=inst[ty:min(ty+patch,h),tx:min(tx+patch,w)]==mid
            hp,wp=tile.shape
            if hp<patch or wp<patch:
                tile=np.pad(tile,((0,patch-hp),(0,patch-wp)),mode='edge')
                mask=np.pad(mask,((0,patch-hp),(0,patch-wp)),mode='constant')
            arr=np.stack((tile.astype(np.float32)/255.,mask.astype(np.float32)),axis=0)[None]
            input_=torch.from_numpy(np.ascontiguousarray(arr)).to(device)
            with torch.inference_mode():
                pred=torch.sigmoid(model(input_))[0,0].cpu().numpy()[:hp,:wp]
            ly,lx=ty-ymin,tx-xmin
            accum[ly:ly+hp,lx:lx+wp]+=pred
            counts[ly:ly+hp,lx:lx+wp]+=1
    # Only the bounding box is needed for one mitochondrial object.
    my0,my1=y0-ymin,y1-ymin;mx0,mx1=x0-xmin,x1-xmin
    p=accum[my0:my1,mx0:mx1]/np.maximum(counts[my0:my1,mx0:mx1],1)
    roi=inst[y0:y1,x0:x1]==mid
    return np.where(roi,p,0).astype('float32'),roi


def full_preview(gray,mito,cr,output,max_side=1500):
    """Write a side-by-side overview PNG.

    Args:
        gray: 2D uint8 TEM image.
        mito: Aligned mitochondrial labels.
        cr: Aligned binary cristae mask.
        output: PNG path with an existing parent directory.
        max_side: Maximum side of each panel in display pixels, default 1500.

    Returns:
        None. Writes grayscale, mito and cristae panels.
    """
    h,w=gray.shape;ratio=min(1.,max_side/max(h,w));dim=(max(1,round(w*ratio)),max(1,round(h*ratio)))
    original=Image.fromarray(gray).resize(dim,Image.Resampling.BILINEAR)
    mm=Image.fromarray((mito>0).astype('uint8')*255).resize(dim,Image.Resampling.NEAREST)
    cc=Image.fromarray((cr>0).astype('uint8')*255).resize(dim,Image.Resampling.NEAREST)
    src=original.convert('RGB')
    m=Image.blend(src,Image.new('RGB',dim,(255,65,80)),.42);m_out=src.copy();m_out.paste(m,mask=mm)
    c=Image.blend(src,Image.new('RGB',dim,(40,220,205)),.68);c_out=src.copy();c_out.paste(c,mask=cc)
    trio=Image.new('RGB',(dim[0]*3,dim[1]));trio.paste(src,(0,0));trio.paste(m_out,(dim[0],0));trio.paste(c_out,(dim[0]*2,0))
    trio.save(output)


def closeups(gray,mito,binary,boxes,rows,out,count=12):
    """Save closeups spanning the observed occupancy range.

    Args:
        gray: 2D uint8 TEM image.
        mito: Aligned mitochondrial labels.
        binary: Aligned binary cristae mask.
        boxes: Mapping from mito ID to native bounds.
        rows: Per-mitochondrion measurement records.
        out: Output directory.
        count: Maximum number of PNGs per image, default 12.

    Returns:
        None. Writes selected overlay PNGs when count is positive.
    """
    if count<=0 or not rows:return
    out.mkdir(parents=True,exist_ok=True)
    # Balanced between low, middle, and high occupancy for failure inspection.
    sorted_rows=sorted(rows,key=lambda r:r['cristae_occupancy_percent'])
    indices=list(dict.fromkeys(np.linspace(0,len(sorted_rows)-1,min(count,len(sorted_rows)),dtype=int).tolist()))
    for idx in indices:
        row=sorted_rows[idx];mid=int(row['mito_id']);y0,y1,x0,x1=boxes[mid]
        y0=max(0,y0-48);y1=min(gray.shape[0],y1+48)
        x0=max(0,x0-48);x1=min(gray.shape[1],x1+48)
        img=gray[y0:y1,x0:x1];mask=mito[y0:y1,x0:x1]==mid;cr=binary[y0:y1,x0:x1]>0
        orig=Image.fromarray(img).convert('RGB')
        mo=make_preview(img,mask)
        co=make_preview(img,mask,cr&mask)
        side=420;dim=(side,side)
        view=Image.new('RGB',(3*side,side),(20,20,20))
        for k,tile in enumerate((orig,mo,co)):
            tile.thumbnail((side,side),Image.Resampling.LANCZOS)
            view.paste(tile,(k*side+(side-tile.width)//2,(side-tile.height)//2))
        view.save(out/f'mito_{mid:05d}_occupancy_{row["cristae_occupancy_percent"]:.1f}.png')


def write_csv(path,rows,fields=None):
    """Write per-mitochondrion records to a UTF-8 CSV.

    Args:
        path: Output CSV Path.
        rows: Sequence of row dictionaries.
        fields: Ordered columns, inferred from rows if omitted.

    Returns:
        None. Replaces the CSV and creates its parent directory.
    """
    if fields is None:fields=list(rows[0]) if rows else ['group','image','mito_id']
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(rows)


def parser():
    """Return the argparse parser for binary cristae prediction."""
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--source',nargs=3,action='append',metavar=('GROUP','TEM_IMAGES','REFINED_MITO_RESULTS'),required=True)
    p.add_argument('--model',type=Path,required=True,help='best_cristae_unet.pt from train_binary_cristae_unet.py')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--device',choices=['auto','cuda','cpu'],default='auto')
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--tile-size',type=int,default=512)
    p.add_argument('--stride',type=int,default=384)
    p.add_argument('--min-mito-px',type=int,default=50)
    p.add_argument('--min-cristae-px',type=int,default=3)
    p.add_argument('--threshold',type=float,default=None,help='Defaults to validation-tuned threshold saved in model')
    p.add_argument('--pixel-size-map',type=Path,help='CSV group,image,pixel_size_nm (recommended)')
    p.add_argument('--pixel-size-nm',type=float,help='Constant calibration ONLY if all images truly share it')
    p.add_argument('--review-per-image',type=int,default=12,help='Save high-resolution per-mito panels')
    p.add_argument('--save-probabilities',action='store_true')
    p.add_argument('--overwrite',action='store_true')
    return p


def main(argv=None):
    """Validate command options and launch prediction.

    Args:
        argv: Command argument strings, or None for process arguments.

    Returns:
        0 on success or 1 for image errors; argparse exits on invalid options.
    """
    p = parser()
    a = p.parse_args(argv)
    if a.tile_size<128 or a.tile_size%8 or a.stride<1 or a.stride>a.tile_size:
        p.error('tile-size >=128 and divisible by 8; 0 < stride <= tile-size')
    if a.pixel_size_map is not None and a.pixel_size_nm is not None:
        p.error('Choose pixel-size-map OR pixel-size-nm')
    if a.pixel_size_nm is not None and (not np.isfinite(a.pixel_size_nm) or a.pixel_size_nm <= 0):
        p.error('Pixel size must be positive and finite')
    if min(a.threads, a.min_mito_px, a.min_cristae_px) < 1 or a.review_per_image < 0:
        p.error('Threads and area filters must be positive; review count must be nonnegative')
    return run_prediction(a)


def run_prediction(a):
    """Run checkpoint inference for named 13500× TEM image groups.

    Args:
        a: Parsed predictor options with source triples, checkpoint and output Paths,
           device and tile settings, thresholds, and optional calibration and review flags.

    Returns:
        0 on success or 1 for image errors. Writes masks, metrics, overlays and metadata.
    """
    pair_sets = {}
    seen_groups = set()
    for group, images, mitos in a.source:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', group) or group.casefold() in seen_groups:
            raise ValueError(f'Invalid or duplicate group name: {group!r}')
        seen_groups.add(group.casefold())
        pair_sets[group] = list_pairs(images, mitos, only_13500=True)
    pixel_sizes = load_pixel_sizes(a.pixel_size_map)
    calibrated = {}
    for group, images, _ in a.source:
        pairs = pair_sets[group]
        counts = Counter(path.name for path, _, _ in pairs)
        for path, _, _ in pairs:
            relative = path.relative_to(Path(images)).as_posix()
            size = a.pixel_size_nm
            if a.pixel_size_map is not None:
                size = pixel_sizes.get((group, relative))
                if size is None and counts[path.name] == 1:
                    size = pixel_sizes.get((group, path.name))
                if size is None:
                    raise ValueError(f'No unambiguous calibration row for {group},{relative}')
            calibrated[group, path] = size

    import torch
    torch.set_num_threads(a.threads)
    device='cuda' if a.device=='auto' and torch.cuda.is_available() else ('cpu' if a.device=='auto' else a.device)
    if device=='cuda' and not torch.cuda.is_available():raise RuntimeError('CUDA unavailable')
    checkpoint=torch.load(a.model,map_location=device,weights_only=True)
    if checkpoint.get('model')!='2channel_binary_cristae_unet_v1':
        raise ValueError('Wrong checkpoint; must be the 2-channel binary cristae U-Net (not Panoptic or MitoNet).')
    Model=model_class();model=Model(int(checkpoint['base_width'])).to(device)
    model.load_state_dict(checkpoint['state_dict']);model.eval()
    threshold=float(a.threshold if a.threshold is not None else checkpoint.get('threshold',.5))
    if not 0<threshold<1:raise ValueError('Threshold must be between 0 and 1')
    a.output.mkdir(parents=True,exist_ok=True)
    cfg={k:(str(v) if isinstance(v,Path) else v) for k,v in vars(a).items() if k!='source'}
    cfg['source'] = [[group, str(images), str(mitos)] for group, images, mitos in a.source]
    cfg['threshold_used'] = threshold
    cfg['device_used'] = device
    write_json(a.output/'run_parameters.json',cfg)
    combined=[];errors=[]
    for group, pairs in pair_sets.items():
        for image_path, mito_path, stem in pairs:
            dest=a.output/f'Cristae_binary_{group}_13500_results'/stem
            out_csv=dest/'per_mito_cristae.csv'
            out_tif=dest/'cristae_binary.tif'
            print(f'{group}: {image_path.name}',flush=True)
            metadata = dest / 'prediction_metadata.json'
            if all(path.is_file() for path in (out_csv, out_tif, metadata)) and not a.overwrite:
                print('  Already exists; reading previous results. Use --overwrite when changing model/parameters.')
                with out_csv.open(newline='') as f:combined.extend(csv.DictReader(f))
                continue
            try:
                im,inst=load_pair(image_path,mito_path)
                gray=gray_uint8(im)
                nm = calibrated[group, image_path]
                objects=list(bbox_for_ids(inst,a.min_mito_px))
                binary=np.zeros(im.shape,dtype=np.uint8)
                probability=np.zeros(im.shape,dtype=np.float16) if a.save_probabilities else None
                rows=[];boxes={}
                for n,(mid,box,area) in enumerate(objects,1):
                    boxes[mid]=box
                    y0,y1,x0,x1=box
                    prob,mito_roi=predict_one_mito(model,device,gray,inst,mid,box,a.tile_size,a.stride)
                    seg,cc=filtered_components((prob>=threshold)&mito_roi,a.min_cristae_px)
                    roi=binary[y0:y1,x0:x1];roi[mito_roi]=seg[mito_roi].astype('uint8')
                    if probability is not None:
                        pr=probability[y0:y1,x0:x1];pr[mito_roi]=prob[mito_roi].astype('float16')
                    crpx=int(seg.sum())
                    length=skeleton_length_px(seg)
                    nm_to_um=nm/1000 if nm else None
                    aum=area*nm_to_um**2 if nm_to_um else ''
                    rows.append(dict(group=group,image=image_path.name,mito_id=mid,
                                     mito_area_px=area,mito_area_um2=aum,
                                     cristae_area_px=crpx,
                                     cristae_area_um2=(crpx*nm_to_um**2 if nm_to_um else ''),
                                     cristae_occupancy_percent=100*crpx/area,
                                     cristae_skeleton_length_px=length,
                                     cristae_skeleton_length_um=(length*nm_to_um if nm_to_um else ''),
                                     cristae_length_density_per_um=(length*nm_to_um/aum if nm_to_um and aum else ''),
                                     cristae_component_count=cc,
                                     component_density_per_um2=(cc/aum if nm_to_um and aum else ''),
                                     pixel_size_nm=(nm if nm is not None else ''),
                                     mito_bbox_y0=y0,mito_bbox_y1=y1,mito_bbox_x0=x0,mito_bbox_x1=x1))
                    if n%20==0 or n==len(objects):print(f'  {n}/{len(objects)} mitochondria',flush=True)
                dest.mkdir(parents=True,exist_ok=True)
                metadata.unlink(missing_ok=True)
                tifffile.imwrite(out_tif,binary,compression='zlib')
                if probability is not None:tifffile.imwrite(dest/'cristae_probability.tif',probability.astype('float32'),compression='zlib')
                write_csv(out_csv,rows)
                full_preview(gray,inst,binary,dest/'TEM_binary_cristae_overlay.png')
                closeups(gray,inst,binary,boxes,rows,dest/'review_mito_closeups',a.review_per_image)
                write_json(metadata,{'image':str(image_path),'mask':str(mito_path),
                   'model':str(a.model),'threshold':threshold,'n_mitochondria':len(rows),'pixel_size_nm':nm})
                combined.extend(rows)
            except Exception as exc:
                print(f'ERROR: {exc}',flush=True)
                traceback.print_exc()
                errors.append(dict(group=group,image=image_path.name,error=repr(exc)))
    write_csv(a.output/'all_per_mito_cristae.csv',combined)
    write_csv(a.output/'errors.csv',errors,['group','image','error'])
    print(f'Completed {len(combined)} mitochondrial records, {len(errors)} image errors. Output={a.output}',flush=True)
    return int(bool(errors))


if __name__ == '__main__':
    raise SystemExit(main())
