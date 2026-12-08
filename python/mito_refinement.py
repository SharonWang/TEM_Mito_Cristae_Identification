"""Review, edit, and export full-resolution MitoNet instance masks locally.

Requires NumPy, tifffile, Pillow, and SciPy. The editor runs in a web browser
and reads named groups of grayscale TEM TIFFs and their corresponding
<image_stem>/mitochondria_instances.tif predictions.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
import re
import shutil
import threading
from datetime import datetime, timezone
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np
import tifffile
from PIL import Image, ImageDraw
from scipy import ndimage

TIFF_EXT = {'.tif', '.tiff'}
MAX_BODY = 2_000_000
MAX_PAINT_POINTS = 15000
MAX_VIEW_PIXELS = 1500 * 1150
MAX_UNDOS = 5


def now():
    """Return the current UTC time as an ISO 8601 string with seconds."""
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def write_json(path: Path, obj):
    """Replace a JSON file through a temporary sibling.

    Args:
        path: Target Path; missing parent folders are created.
        obj: JSON-serializable value.

    Returns:
        None. Writes UTF-8 JSON at path.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding='utf-8')
    os.replace(tmp, path)


def atomic_tiff(path: Path, array):
    """Replace an instance TIFF through a temporary sibling.

    Args:
        path: Target Path; missing parent folders are created.
        array: Array of labels representable as uint32; background is 0.

    Returns:
        None. Writes a uint32 grayscale TIFF at path.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.partial.tif')
    tifffile.imwrite(tmp, np.asarray(array, dtype=np.uint32), photometric='minisblack')
    os.replace(tmp, path)


def safe_stem(img: Path, root: Path):
    """Map a TIFF to its flattened inference output directory name.

    Args:
        img: TIFF Path under root.
        root: Image-tree root Path.

    Returns:
        String stem without extension, with directory separators replaced by '__'.
    """
    rel = img.relative_to(root)
    return rel.with_suffix('').as_posix().replace('/', '__')


def resolve_groups(args):
    """Translate current or legacy CLI group options.

    Args:
        args: Parsed namespace with groups and the optional EATE/LATE image and result paths.

    Returns:
        List of (group name, image Path, result Path) tuples.
    """
    legacy = [args.eate_images, args.eate_results, args.late_images, args.late_results]
    if args.groups and any(v is not None for v in legacy):
        raise ValueError('Choose repeated --group triples OR legacy --eate/--late flags, not both')
    if args.groups:
        specs = [(name, Path(images), Path(results)) for name, images, results in args.groups]
    elif all(v is not None for v in legacy):
        specs = [('EATE', args.eate_images, args.eate_results),
                 ('LATE', args.late_images, args.late_results)]
    else:
        raise ValueError('Specify one or more --group NAME IMAGE_DIR RESULT_DIR triples')

    return specs


def validate_groups(groups):
    """Normalize and validate named study groups.

    Args:
        groups: Iterable of (name, image directory, results directory) triples.

    Returns:
        List of normalized triples. Names must be unique and contain only letters, digits, underscores, or hyphens, beginning with a letter or digit.
    """
    specs = [(name, Path(images), Path(results)) for name, images, results in groups]
    if not specs:
        raise ValueError('Provide at least one group')
    seen = set()
    for name, _images, _results in specs:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', name):
            raise ValueError(f'Invalid group name {name!r}: use letters, digits, _ or -')
        name_key = name.casefold() if os.name == 'nt' else name
        if name_key in seen:
            raise ValueError(f'Duplicate group: {name!r}')
        seen.add(name_key)
    return specs


def init_workspace(workspace, groups, *, rebuild=False):
    """Match original images and masks and create a review manifest.

    Args:
        workspace: Directory path for the manifest and future corrections.
        groups: Iterable of (name, image directory, results directory) triples.
        rebuild: Replace an existing manifest if True; defaults to False. Back up the workspace before rebuilding because review statuses reset.

    Returns:
        Path to manifest.json, which contains matched images, masks, shapes, and pending statuses. Missing predictions are reported and skipped.
    """
    ws = Path(workspace).expanduser().resolve()
    manifest_path = ws / 'manifest.json'
    if manifest_path.exists() and not rebuild:
        raise RuntimeError(f'Workspace already exists: {manifest_path}. Refusing to overwrite. '
                           'Use a new workspace or --rebuild (only if corrections are backed up).')
    specs = validate_groups(groups)
    entries = []
    matched = {}
    for group, images, results in specs:
        img_root = images.expanduser().resolve()
        res_root = results.expanduser().resolve()
        if not img_root.is_dir() or not res_root.is_dir():
            raise FileNotFoundError(f'{group}: image/results folder not found: {img_root}, {res_root}')
        ims = sorted(p for p in img_root.rglob('*') if p.is_file() and p.suffix.lower() in TIFF_EXT)
        if not ims:
            raise RuntimeError(f'No TIFF images under {img_root}')
        matched[group] = 0
        seen_stems = set()
        for img in ims:
            stem = safe_stem(img, img_root)
            stem_key = stem.casefold() if os.name == 'nt' else stem
            if stem_key in seen_stems:
                raise ValueError(f'{group}: multiple TIFFs map to output stem {stem!r}')
            seen_stems.add(stem_key)
            pred = res_root / stem / 'mitochondria_instances.tif'
            if not pred.exists():
                print(f'WARNING: missing mask; skipping {group}/{stem} ({pred})')
                continue
            with tifffile.TiffFile(img) as t:
                ishape = tuple(t.series[0].shape)
            with tifffile.TiffFile(pred) as t:
                mshape = tuple(t.series[0].shape)
                mdtype = t.series[0].dtype
            if len(ishape) != 2 or ishape != mshape or mdtype.kind not in 'ui':
                raise RuntimeError(f'Invalid image/mask match: {img} {ishape}, {pred} {mshape} {mdtype}')
            entries.append(dict(key=f'{group}::{stem}', group=group, stem=stem,
                                image=str(img), original_mask=str(pred),
                                shape=list(ishape), status='pending', reviewed_at=None))
            matched[group] += 1
    if not entries:
        raise RuntimeError('No matching TIFF images and mitochondria_instances.tif masks found.')
    ws.mkdir(parents=True, exist_ok=True)
    write_json(manifest_path, entries)
    print(f'Workspace: {ws}\nMatched {len(entries)} images: ' +
          ', '.join(f'{g}={matched[g]}' for g in matched))
    print('Original masks will NOT be modified. Start server with:')
    print(f'  python -m python.mito_refinement serve --workspace "{ws}"')
    return manifest_path


def corrected_path(ws: Path, item):
    """Identify the correction TIFF location for one image.

    Args:
        ws: Review workspace Path.
        item: Manifest dictionary containing group and stem.

    Returns:
        Destination Path below corrected_masks.
    """
    return ws / 'corrected_masks' / item['group'] / item['stem'] / 'mitochondria_instances.tif'


def mask_source(ws: Path, item):
    """Select the most recent saved mask for an image.

    Args:
        ws: Review workspace Path.
        item: Manifest dictionary with group, stem, and original_mask.

    Returns:
        Path to the correction if present, otherwise the original prediction.
    """
    correction = corrected_path(ws, item)
    return correction if correction.exists() else Path(item['original_mask'])


def load_image(path: Path):
    """Read a grayscale TEM image.

    Args:
        path: Path to one 2D TIFF with integer or floating-point pixels.

    Returns:
        2D NumPy array, memory mapped when supported.
    """
    try:
        arr = tifffile.memmap(path)
    except Exception:
        arr = tifffile.imread(path)
    arr = np.asarray(arr)
    if arr.ndim != 2 or arr.dtype.kind not in 'uif':
        raise ValueError(f'Expected grayscale 2D TEM image: {path} {arr.shape}/{arr.dtype}')
    return arr


def load_mask(path: Path, shape):
    """Read an editable instance mask.

    Args:
        path: TIFF Path for integral labels with background 0.
        shape: Expected (height, width) matching the TEM image.

    Returns:
        Writable uint32 NumPy array of the requested shape.
    """
    mask = tifffile.imread(path)
    if mask.ndim != 2 or mask.shape != shape or mask.dtype.kind not in 'ui':
        raise ValueError(f'Invalid instance labels: {path} {mask.shape}/{mask.dtype}, expected {shape}')
    if int(mask.max()) >= np.iinfo(np.uint32).max:
        raise ValueError('Instance label ID overflow')
    return mask.astype(np.uint32, copy=True)


def robust_limits(img):
    """Estimate grayscale display contrast from a subsample.

    Args:
        img: 2D image array; nonfinite samples are ignored.

    Returns:
        Ordered (low, high) display limits from the 0.5th and 99.5th percentiles, with a fallback for flat or empty samples.
    """
    h,w = img.shape
    sample = np.asarray(img[::max(1,h//700), ::max(1,w//700)], dtype=np.float32)
    sample = sample[np.isfinite(sample)]
    if not sample.size:
        return 0., 1.
    lo,hi = np.percentile(sample,[0.5,99.5])
    if hi <= lo:
        hi = lo+1
    return float(lo),float(hi)


def preview_crop(img, mask, x0, y0, zoom, cw, ch, lo, hi, selected=0, overlay=True):
    # Each viewport coordinate (u,v) corresponds to image (x0+u/zoom, y0+v/zoom).
    """Render an image viewport with optional mask coloring.

    Args:
        img: 2D grayscale image array.
        mask: Aligned instance label array.
        x0, y0: View origin in native image pixels.
        zoom: Display pixels per native image pixel.
        cw, ch: Canvas width and height in display pixels.
        lo, hi: Ordered intensity bounds for contrast scaling.
        selected: Instance ID highlighted in yellow, default 0.
        overlay: Include red mask overlay when True, the default.

    Returns:
        RGB Pillow image of size (cw, ch).
    """
    h,w=img.shape
    x1=int(np.ceil(x0+cw/zoom)); y1=int(np.ceil(y0+ch/zoom))
    left=max(0,int(np.floor(x0))); top=max(0,int(np.floor(y0)))
    right=min(w,x1); bottom=min(h,y1)
    canvas=Image.new('RGB',(cw,ch),(24,28,33))
    if left>=right or top>=bottom:
        return canvas
    crop=np.asarray(img[top:bottom,left:right],dtype=np.float32)
    pixels=np.uint8(np.clip((crop-lo)*255/(hi-lo),0,255))
    # Single raster resize so 16-bit inputs work uniformly in Pillow.
    xdst=int(round((left-x0)*zoom)); ydst=int(round((top-y0)*zoom))
    dw=max(1,int(round((right-left)*zoom)));dh=max(1,int(round((bottom-top)*zoom)))
    gray=Image.fromarray(pixels,'L').resize((dw,dh),Image.Resampling.BILINEAR).convert('RGB')
    if overlay:
        mc=mask[top:bottom,left:right]
        covered=Image.fromarray(np.asarray(mc>0,dtype=np.uint8)*255,'L').resize((dw,dh),Image.Resampling.NEAREST)
        red=Image.new('RGB',(dw,dh),(232,56,75))
        mixed=Image.blend(gray,red,0.44)
        gray.paste(mixed,mask=covered)
        if selected>0:
            sc=Image.fromarray(np.asarray(mc==selected,dtype=np.uint8)*255,'L').resize((dw,dh),Image.Resampling.NEAREST)
            yellow=Image.new('RGB',(dw,dh),(255,220,45))
            selected_mix=Image.blend(gray,yellow,0.50)
            gray.paste(selected_mix,mask=sc)
    canvas.paste(gray,(xdst,ydst))
    return canvas


def make_red_preview(img, mask, path, max_side=1600):
    """Save a full-image red mask overlay for QC.

    Args:
        img: 2D grayscale image array.
        mask: Aligned instance label array.
        path: Output PNG Path.
        max_side: Maximum rendered side in pixels, default 1600.

    Returns:
        None. Writes the overlay PNG.
    """
    lo,hi=robust_limits(img)
    h,w=img.shape
    s=min(1.,float(max_side)/max(h,w))
    pixels=np.uint8(np.clip((np.asarray(img,dtype=np.float32)-lo)*255/(hi-lo),0,255))
    dim=(max(1,round(w*s)),max(1,round(h*s)))
    gray=Image.fromarray(pixels,'L').resize(dim,Image.Resampling.BILINEAR).convert('RGB')
    red=Image.new('RGB',dim,(232,56,75))
    blend=Image.blend(gray,red,.48)
    m=Image.fromarray(np.uint8(mask>0)*255,'L').resize(dim,Image.Resampling.NEAREST)
    gray.paste(blend,mask=m)
    path.parent.mkdir(parents=True,exist_ok=True)
    gray.save(path)


def bounding_box(points, radius, shape):
    """Bound a drawing operation within an image.

    Args:
        points: Sequence of finite (x, y) native pixel coordinates.
        radius: Brush radius in pixels used for padding.
        shape: Image (height, width) in pixels.

    Returns:
        Clipped (x0, y0, x1, y1) integer bounds with exclusive upper limits.
    """
    a=np.asarray(points,dtype=np.float64)
    if a.ndim!=2 or a.shape[1]!=2 or not len(a):
        raise ValueError('Missing or invalid drawing points')
    if not np.isfinite(a).all() or len(a)>MAX_PAINT_POINTS:
        raise ValueError('Invalid drawing coordinates')
    h,w=shape
    pad=max(2,int(radius)+3)
    x0=max(0,int(np.floor(a[:,0].min()))-pad)
    y0=max(0,int(np.floor(a[:,1].min()))-pad)
    x1=min(w,int(np.ceil(a[:,0].max()))+pad+1)
    y1=min(h,int(np.ceil(a[:,1].max()))+pad+1)
    if x0>=x1 or y0>=y1:
        raise ValueError('Drawing outside image')
    return x0,y0,x1,y1


def raster_stroke(points,bbox,radius,polygon=False):
    """Rasterize a brush stroke or filled polygon.

    Args:
        points: Native image (x, y) coordinates.
        bbox: Crop bounds (x0, y0, x1, y1), with exclusive upper limits.
        radius: Brush radius in pixels.
        polygon: Fill a polygon instead of drawing a brush stroke if True.

    Returns:
        Boolean mask relative to bbox.
    """
    x0,y0,x1,y1=bbox
    im=Image.new('L',(x1-x0,y1-y0),0)
    d=ImageDraw.Draw(im)
    p=[(round(float(x)-x0),round(float(y)-y0)) for x,y in points]
    if polygon:
        if len(p)<3:
            raise ValueError('Polygon needs at least 3 vertices')
        d.polygon(p,fill=255)
    else:
        r=int(radius)
        if len(p)>1:
            d.line(p,fill=255,width=2*r+1,joint='curve')
        for x,y in p:
            d.ellipse((x-r,y-r,x+r,y+r),fill=255)
    return np.asarray(im)>0


class Editor:
    def __init__(self,ws):
        """Load the workspace and start with no image selected.

        Args:
            ws: Workspace Path containing manifest.json.

        Returns:
            None. Initializes in-memory editor state and its lock.
        """
        self.ws=ws
        self.manifest_path=ws/'manifest.json'
        self.items=json.loads(self.manifest_path.read_text(encoding='utf-8'))
        self.index={e['key']:e for e in self.items}
        self.active=None
        self.image=None
        self.mask=None
        self.low=0;self.high=255
        self.undo=[]
        self.dirty=False
        self.lock=threading.RLock()

    def select(self,key):
        """Switch to an image after checking that pending edits are saved.

        Args:
            key: Unique manifest image key.

        Returns:
            None. Loads the image and current mask and resets undo history.
        """
        if key not in self.index:
            raise ValueError('Unknown image key')
        if self.active==key:
            return
        if self.dirty:
            raise ValueError('Unsaved changes in current image. Save before changing images.')
        item=self.index[key]
        img=load_image(Path(item['image']))
        mask=load_mask(mask_source(self.ws,item),img.shape)
        self.active=key
        self.image=img;self.mask=mask
        self.low,self.high=robust_limits(img)
        self.undo=[];self.dirty=False

    def summary(self):
        """Return active image metadata, label counts, status, and dirty state, or an empty dictionary before selection."""
        if self.active is None:
            return {}
        a=self.index[self.active]
        ids=np.unique(self.mask)
        return dict(key=self.active,group=a['group'],stem=a['stem'],status=a['status'],
                    width=int(self.image.shape[1]),height=int(self.image.shape[0]),
                    objects=int(np.count_nonzero(ids)),max_label=int(ids.max()),dirty=self.dirty)

    def push_undo(self,bbox):
        """Save a copy of the affected mask region for undo.

        Args:
            bbox: Native pixel crop bounds (x0, y0, x1, y1), with exclusive upper limits.

        Returns:
            None. Keeps up to MAX_UNDOS recent edits.
        """
        x0,y0,x1,y1=bbox
        self.undo.append((bbox,self.mask[y0:y1,x0:x1].copy()))
        if len(self.undo)>MAX_UNDOS:
            self.undo.pop(0)

    def act(self,body):
        """Perform an editor operation on the active image.

        Args:
            body: Dictionary with image key and mode, and mode-specific label IDs, pixel coordinates, stroke points, or brush radius.

        Returns:
            Response dictionary with a status message, image summary, and selected label when applicable.
        """
        key=body.get('key')
        self.select(key)
        mode=body.get('mode')
        h,w=self.mask.shape
        if mode=='undo':
            if not self.undo:
                return dict(message='Nothing to undo',**self.summary())
            (x0,y0,x1,y1),prev=self.undo.pop()
            self.mask[y0:y1,x0:x1]=prev
            self.dirty=True
            return dict(message='Undid last edit',**self.summary())
        if mode=='select':
            x=int(body.get('x',-1));y=int(body.get('y',-1))
            val=int(self.mask[y,x]) if 0<=x<w and 0<=y<h else 0
            return dict(selected=val,message=f'Selected label {val}',**self.summary())
        if mode in ('delete','merge'):
            target=int(body.get('label',0))
            if target<=0 or target>int(self.mask.max()) or not np.any(self.mask==target):
                raise ValueError('Select a valid existing mitochondrial label first')
            if mode=='delete':
                change_label=target
                msg=f'Deleted mitochondrial instance {target}'
            else:
                second=int(body.get('other',0))
                if second<=0 or second==target or not np.any(self.mask==second):
                    raise ValueError('Click a DIFFERENT labeled mitochondrion to merge')
                change_label=second
                msg=f'Merged instance {second} into {target}'
            ys,xs=np.where(self.mask==change_label)
            x0,x1=int(xs.min()),int(xs.max())+1
            y0,y1=int(ys.min()),int(ys.max())+1
            self.push_undo((x0,y0,x1,y1))
            cropped=self.mask[y0:y1,x0:x1]
            cropped[cropped==change_label]=0 if mode=='delete' else target
            self.dirty=True
            return dict(message=msg,**self.summary())
        if mode not in ('paint-new','paint-selected','erase','polygon-new','polygon-selected','polygon-erase','split'):
            raise ValueError('Unknown editing tool')
        points=body.get('points',[])
        if not isinstance(points,list):
            raise ValueError('Points must be an array')
        r=int(body.get('radius',2))
        if r<1 or r>150:
            raise ValueError('Brush radius must be 1–150 native image pixels')
        ispoly=mode.startswith('polygon')
        if mode=='split':
            target=int(body.get('label',0))
            if target<=0 or not np.any(self.mask==target):
                raise ValueError('Select one mitochondrion before using Split')
        elif mode in ('paint-selected','polygon-selected'):
            target=int(body.get('label',0))
            if target<=0 or not np.any(self.mask==target):
                raise ValueError('Select an existing mitochondrion first')
        elif mode in ('paint-new','polygon-new'):
            target=int(self.mask.max())+1
            if target>=np.iinfo(np.uint32).max:
                raise ValueError('Label ID range exhausted')
        else:
            target=0
        b=bounding_box(points,r if not ispoly else 0,self.mask.shape)
        m=raster_stroke(points,b,r,polygon=ispoly)
        x0,y0,x1,y1=b
        roi=self.mask[y0:y1,x0:x1]
        if mode!='split':
            self.push_undo(b)
        if mode=='split':
            ys,xs=np.where(self.mask==target)
            sx0,sx1=int(xs.min()),int(xs.max())+1
            sy0,sy1=int(ys.min()),int(ys.max())+1
            self.push_undo((sx0,sy0,sx1,sy1))
            # Cut ONLY target object's pixels. Process only its bounding rectangle.
            hit=m & (roi==target)
            roi[hit]=0
            crop=self.mask[sy0:sy1,sx0:sx1]
            labels,n=ndimage.label(crop==target, structure=np.ones((3,3),np.uint8))
            if n<2:
                # Restore if cut did not actually split into at least 2 components.
                (x0u,y0u,x1u,y1u),before=self.undo.pop()
                self.mask[y0u:y1u,x0u:x1u]=before
                return dict(message='Cut did not separate the selected instance: draw fully across its boundary.',**self.summary())
            sizes=np.bincount(labels.ravel()); sizes[0]=0
            largest=int(np.argmax(sizes))
            next_id=int(self.mask.max())
            for k in range(1,n+1):
                if k!=largest:
                    next_id+=1
                    crop[labels==k]=next_id
            msg=f'Split instance {target} into {n} connected components'
        elif mode in ('erase','polygon-erase'):
            roi[m]=0
            msg='Erased pixels'
        else:
            # Protect other labeled mitochondria: extension/addition only paints background
            eligible=m & ((roi==0) | (roi==target))
            roi[eligible]=target
            msg=f'Painted mitochondrial instance {target} (background only; other labels protected)'
        self.dirty=True
        return dict(selected=target if target else body.get('label',0),message=msg,**self.summary())

    def save(self,key,status):
        """Save the correction TIFF and update review status.

        Args:
            key: Manifest image key.
            status: One of reviewed, uncertain, or in_progress.

        Returns:
            Response dictionary with the saved path and current image summary.
        """
        self.select(key)
        if status not in ('reviewed','uncertain','in_progress'):
            raise ValueError('Invalid status')
        item=self.index[key]
        path=corrected_path(self.ws,item)
        atomic_tiff(path,self.mask)
        item['status']=status;item['reviewed_at']=now() if status=='reviewed' else None
        write_json(self.manifest_path,self.items)
        self.dirty=False;self.undo=[]
        return dict(message=f'Saved corrected mask: {path}',**self.summary())


HTML = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"/>
<title>Full image MitoNet correction</title>
<style>
*{box-sizing:border-box}body{background:#111821;color:#e9eff6;font:14px system-ui,Arial,sans-serif;margin:0}
header{background:#263444;padding:12px 18px;font-size:17px;font-weight:700}
main{display:grid;grid-template-columns:minmax(530px,1fr) 340px;gap:12px;padding:12px}
.panel{background:#243140;border:1px solid #46586e;border-radius:8px;padding:12px}
#viewport{display:block;width:100%;height:auto;image-rendering:auto;border:1px solid #718198;touch-action:none;cursor:crosshair;background:#1b2027}
.controls{display:flex;align-items:center;flex-wrap:wrap;gap:4px;margin-top:8px}
button,select,input{background:#35485d;border:1px solid #70839b;border-radius:5px;color:#f4f7fc;padding:7px;margin:2px}
button{cursor:pointer}button:hover{background:#516c86}button.primary{background:#137f71}button.warn{background:#8b5551}
select{width:100%}label{display:block;color:#bbc9d8;margin-top:9px;margin-bottom:4px}
#log{color:#b6cadd;white-space:pre-wrap;line-height:1.55;font-size:12px;max-height:160px;overflow:auto}
small{color:#b8c6d8;display:block;line-height:1.45}#file{color:#d5e5f5;margin:6px 0;word-break:break-word}
#status{color:#a9c1d2;margin:10px 0 3px;min-height:16px}h3{margin:13px 0 6px;font-size:14px}
@media(max-width:1000px){main{grid-template-columns:1fr}}
</style></head><body>
<header>Empanada / MitoNet — full-resolution mitochondrial mask correction (local only)</header>
<main><div class="panel">
  <div id="file">Loading...</div>
  <canvas id="viewport" width="1000" height="740"></canvas>
  <div class="controls">
    <button id="zin">Zoom +</button><button id="zout">Zoom −</button>
    <button id="fit">Fit whole image</button>
    <button id="pan">Tool: Pan</button>
    <button id="overlay">Red overlay ON</button>
  </div>
  <div id="status">Loading...</div>
  <small>Scroll wheel: zoom at cursor. Right mouse drag, or hold Space and drag: pan. Left drag: brush or draw a cut. Polygon: click vertices, then Finish. All edits operate on original-resolution mask pixels.</small>
</div>
<div class="panel">
<label>Image to review</label><select id="choose"></select>
<div class="controls"><button id="prev">◀ Previous</button><button id="next">Next ▶</button></div>
<small id="meta"></small>
<h3>Editing tools</h3>
<select id="tool">
<option value="select">Select object (click)</option>
<option value="paint-new">Brush NEW mitochondrion (drag)</option>
<option value="paint-selected">Brush EXTEND selected mitochondrion (drag)</option>
<option value="erase">Eraser (drag)</option>
<option value="polygon-new">Polygon NEW mitochondrion (click vertices)</option>
<option value="polygon-selected">Polygon EXTEND selected (click vertices)</option>
<option value="polygon-erase">Polygon erase (click vertices)</option>
<option value="split">SPLIT selected object — draw cut across it</option>
<option value="delete">DELETE whole object (click)</option>
<option value="merge">MERGE clicked object into selected object (click)</option>
</select>
<label>Brush radius (original image pixels)</label><input id="radius" type="number" value="8" min="1" max="150" step="1" style="width:90px"/>
<div class="controls"><button id="finish">Finish polygon</button><button id="cancel">Cancel polygon</button><button id="undo">Undo last edit</button></div>
<div class="controls"><button id="save" class="primary">Save as REVIEWED</button><button id="progress">Save (in progress)</button><button id="uncertain">Save as UNCERTAIN</button></div>
<div class="controls"><button id="deleteAll" class="warn">Delete selected instance</button></div>
<small>Active instance: <b id="selected">none</b>. To split touching mitochondria, select the merged instance and draw a cut crossing it completely. To extend one instance, select it first. New/extend tools do not overwrite other existing positive labels.</small>
<h3>Editing status</h3><pre id="log">Ready.</pre>
</div></main>
<script>
const C=document.querySelector('#viewport'), ctx=C.getContext('2d'), tool=document.querySelector('#tool');
const get=id=>document.getElementById(id), W=C.width,H=C.height;
let items=[],index=0,info=null,sel=0,viewX=0,viewY=0,zoom=1,overlay=true,dirty=false,panMode=false;
let drawPoints=[],poly=[],drawing=false,panning=false,px=0,py=0,space=false,seq=0;
const previewCanvas=document.createElement('canvas');previewCanvas.width=W;previewCanvas.height=H;const previewCtx=previewCanvas.getContext('2d');
function log(s){get('log').textContent=s;}
function updateLabel(){get('selected').textContent=sel||'none';get('status').textContent=info?`${info.group}/${info.stem} · ${info.objects} objects · ${info.width}×${info.height} px${dirty?' · UNSAVED':''}`:''}
function current(){return items[index]};
function pointer(e){let r=C.getBoundingClientRect();return [(e.clientX-r.left)*W/r.width,(e.clientY-r.top)*H/r.height]}
function imgCoord(e){let [u,v]=pointer(e);return [Math.floor(viewX+u/zoom),Math.floor(viewY+v/zoom)]}
function clampView(){if(!info)return;let ww=W/zoom,hh=H/zoom;
  viewX=Math.max(-Math.max(0,ww-info.width)*0.5, Math.min(info.width- Math.min(ww,info.width),viewX));
  viewY=Math.max(-Math.max(0,hh-info.height)*0.5, Math.min(info.height-Math.min(hh,info.height),viewY));}
function fit(){if(!info)return;zoom=Math.min(W/info.width,H/info.height);viewX=(info.width-W/zoom)/2;viewY=(info.height-H/zoom)/2;redraw();}
async function jsonReq(url,obj){let options=obj?{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(obj)}:{};
 const r=await fetch(url,options);let a=await r.json();if(!r.ok)throw Error(a.error||('HTTP '+r.status));return a;}
async function redraw(){if(!info)return;let my=++seq;const q=new URLSearchParams({key:current().key,x:viewX,y:viewY,zoom,width:W,height:H,selected:sel,overlay:overlay?1:0});
 try{let resp=await fetch('/api/render?'+q);if(!resp.ok)throw Error(await resp.text());const b=await resp.blob();if(my!==seq)return;const img=await createImageBitmap(b);if(my!==seq){img.close();return;}previewCtx.drawImage(img,0,0,W,H);img.close();draftPreview();}catch(e){log('Render: '+e.message)}}
function draftPreview(){ctx.drawImage(previewCanvas,0,0,W,H);paintDraft()}
function paintDraft(){if(!drawPoints.length && !poly.length)return;let p=drawPoints.length?drawPoints:poly;ctx.save();ctx.strokeStyle='#20F1FF';ctx.fillStyle='#20F1FF';ctx.lineWidth=2;ctx.beginPath();p.forEach(([x,y],i)=>{let xx=(x-viewX)*zoom, yy=(y-viewY)*zoom;i?ctx.lineTo(xx,yy):ctx.moveTo(xx,yy)});ctx.stroke();p.forEach(([x,y])=>{ctx.fillRect((x-viewX)*zoom-2,(y-viewY)*zoom-2,4,4)});ctx.restore()}
async function refresh(){items=await jsonReq('/api/list');if(!items.length){log('No images in manifest');return;}get('choose').innerHTML='';items.forEach((a,i)=>{let op=document.createElement('option');op.value=i;op.textContent=`${a.group} / ${a.stem} [${a.status}]`;get('choose').appendChild(op)});await load(0,true)}
async function load(i,force=false){if(!force&&dirty){log('Unsaved edits: use Save as REVIEWED, in progress, or uncertain before switching images.');get('choose').value=index;return;}const previous=index;index=Math.max(0,Math.min(items.length-1,i));try{info=await jsonReq('/api/state?key='+encodeURIComponent(current().key));dirty=info.dirty;sel=0;poly=[];drawPoints=[];get('choose').value=index;get('meta').textContent=`Image ${index+1}/${items.length} | ${info.status} | original mask IDs retained`;get('file').textContent=`${info.group} / ${info.stem}`;updateLabel();fit();}catch(e){index=previous;get('choose').value=previous;log('Cannot switch: '+e.message)}}
async function edit(mode,points,other=0){try{const b={key:current().key,mode,points,radius:+get('radius').value||8,label:sel,other};let a=await jsonReq('/api/action',b);if('selected' in a)sel=a.selected;info=a;dirty=a.dirty;updateLabel();log(a.message||'Edit performed');await redraw();}catch(e){log('ERROR: '+e.message)}}
async function actionAtPoint(mode,x,y){try{let a;if(mode==='select') a=await jsonReq('/api/action',{key:current().key,mode,x,y});
 else if(mode==='delete') {let probe=await jsonReq('/api/action',{key:current().key,mode:'select',x,y});if(!probe.selected)return;a=await jsonReq('/api/action',{key:current().key,mode:'delete',label:probe.selected});if(sel===probe.selected)sel=0;}
 else if(mode==='merge') {let probe=await jsonReq('/api/action',{key:current().key,mode:'select',x,y});a=await jsonReq('/api/action',{key:current().key,mode:'merge',label:sel,other:probe.selected});}
 if(a){if(mode==='select')sel=a.selected;info=a;dirty=a.dirty;updateLabel();log(a.message);await redraw()}}catch(e){log('ERROR: '+e.message)}}
C.addEventListener('contextmenu',e=>e.preventDefault());
window.addEventListener('keydown',e=>{if(e.code==='Space'&&e.target.tagName!=='INPUT'){e.preventDefault();space=true}});
window.addEventListener('keyup',e=>{if(e.code==='Space')space=false});
C.addEventListener('pointerdown',e=>{if(!info)return;e.preventDefault();C.setPointerCapture(e.pointerId);
 if(e.button===2||e.button===1||space||panMode){panning=true;[px,py]=pointer(e);return;}
 let xy=imgCoord(e);if(tool.value.startsWith('polygon')){poly.push(xy);draftPreview();return;}
 if(['select','delete','merge'].includes(tool.value)){actionAtPoint(tool.value,xy[0],xy[1]);return;}
 drawing=true;drawPoints=[xy];draftPreview();});
C.addEventListener('pointermove',e=>{if(panning){let [x,y]=pointer(e);viewX-=(x-px)/zoom;viewY-=(y-py)/zoom;px=x;py=y;clampView();redraw();return;}
 if(drawing){const xy=imgCoord(e), last=drawPoints[drawPoints.length-1];if(xy[0]!==last[0]||xy[1]!==last[1])drawPoints.push(xy);draftPreview();}});
C.addEventListener('pointerup',e=>{if(panning){panning=false;return;}if(!drawing)return;drawing=false;const points=drawPoints;drawPoints=[];edit(tool.value,points);});
C.addEventListener('pointercancel',()=>{drawing=false;panning=false;drawPoints=[];redraw()});
C.addEventListener('wheel',e=>{if(!info)return;e.preventDefault();let [u,v]=pointer(e),old=zoom,zoomnew=zoom*(e.deltaY<0?1.3:1/1.3);zoom=Math.max(0.06,Math.min(12,zoomnew));viewX+=(u/old)-(u/zoom);viewY+=(v/old)-(v/zoom);clampView();redraw()},{passive:false});
get('finish').onclick=()=>{if(poly.length<3){log('Polygon needs >=3 vertices');return;}const points=poly;poly=[];edit(tool.value,points)};
get('cancel').onclick=()=>{poly=[];drawPoints=[];draftPreview()};
get('undo').onclick=()=>edit('undo',[]);
get('deleteAll').onclick=()=>{if(!sel){log('Select a label first');return;}if(confirm('Delete ALL pixels of instance '+sel+'?'))edit('delete',[])};
async function save(status){try{let a=await jsonReq('/api/save',{key:current().key,status});info=a;dirty=false;items[index].status=status;get('choose').options[index].textContent=`${current().group} / ${current().stem} [${status}]`;get('meta').textContent=`Image ${index+1}/${items.length} | ${status} | original mask IDs retained`;updateLabel();log(a.message)}catch(e){log('SAVE ERROR: '+e.message)}}
get('save').onclick=()=>save('reviewed');get('progress').onclick=()=>save('in_progress');get('uncertain').onclick=()=>save('uncertain');
get('choose').onchange=()=>load(+get('choose').value);get('prev').onclick=()=>load(index-1);get('next').onclick=()=>load(index+1);
get('fit').onclick=fit;get('zin').onclick=()=>{zoom=Math.min(12,zoom*1.4);clampView();redraw()};get('zout').onclick=()=>{zoom=Math.max(.06,zoom/1.4);clampView();redraw()};
get('pan').onclick=()=>{panMode=!panMode;get('pan').textContent='Tool: '+(panMode?'Pan ON':'Pan OFF')};
get('overlay').onclick=()=>{overlay=!overlay;get('overlay').textContent='Red overlay '+(overlay?'ON':'OFF');redraw()};
window.addEventListener('beforeunload',e=>{if(dirty){e.preventDefault();e.returnValue='';}});
refresh().catch(e=>log('STARTUP ERROR: '+e.message));
</script></body></html>'''


def serve(workspace, *, host='127.0.0.1', port=8765):
    """Run the local browser editor until interrupted.

    Args:
        workspace: Directory with the review manifest.
        host: IPv4 loopback address or localhost, default 127.0.0.1.
        port: TCP port, default 8765.

    Returns:
        None. Blocks while serving and writes corrections when requested.
    """
    ws = Path(workspace).expanduser().resolve()
    if host not in ('127.0.0.1', 'localhost'):
        raise ValueError('Choose an IPv4 loopback host: 127.0.0.1 or localhost.')
    ed = Editor(ws)

    class Handler(BaseHTTPRequestHandler):
        def respond(self,payload,status=200):
            """Send a JSON response.

            Args:
                payload: JSON-serializable response data.
                status: HTTP status code, default 200.

            Returns:
                None. Writes headers and body to the connected client.
            """
            b=json.dumps(payload,ensure_ascii=False,allow_nan=False).encode('utf-8')
            self.send_response(status);self.send_header('Content-Type','application/json; charset=utf-8')
            self.send_header('Cache-Control','no-store');self.send_header('Content-Length',str(len(b)))
            self.end_headers();self.wfile.write(b)
        def text(self,data,content_type='text/html; charset=utf-8'):
            """Send a pre-encoded HTTP response.

            Args:
                data: Response body bytes.
                content_type: MIME type, default UTF-8 HTML.

            Returns:
                None. Writes a successful response to the client.
            """
            self.send_response(200);self.send_header('Content-Type',content_type)
            self.send_header('Cache-Control','no-store');self.send_header('Content-Length',str(len(data)))
            self.end_headers();self.wfile.write(data)
        def do_GET(self):
            """Handle read requests for the editor page, image states, and PNG previews."""
            u=urlparse(self.path);q=parse_qs(u.query)
            try:
                if u.path=='/':
                    self.text(HTML.encode('utf-8'));return
                if u.path=='/api/list':
                    with ed.lock:
                        self.respond([{k:e[k] for k in ('key','group','stem','status')} for e in ed.items]);return
                if u.path=='/api/state':
                    with ed.lock:
                        ed.select(q.get('key',[''])[0]);self.respond(ed.summary());return
                if u.path=='/api/render':
                    with ed.lock:
                        ed.select(q.get('key',[''])[0])
                        x=float(q.get('x',['0'])[0]);y=float(q.get('y',['0'])[0]);z=float(q.get('zoom',['1'])[0])
                        cw=int(q.get('width',['1000'])[0]);ch=int(q.get('height',['740'])[0])
                        selected=int(q.get('selected',['0'])[0]);show=q.get('overlay',['1'])[0]=='1'
                        if not np.isfinite([x,y,z]).all() or z<0.04 or z>15 or cw<1 or ch<1 or cw*ch>MAX_VIEW_PIXELS or selected<0:
                            raise ValueError('Invalid viewport coordinates')
                        im=preview_crop(ed.image,ed.mask,x,y,z,cw,ch,ed.low,ed.high,selected,show)
                        b=io.BytesIO();im.save(b,format='PNG');self.text(b.getvalue(),'image/png');return
                self.send_error(404)
            except Exception as exc:self.respond({'error':str(exc)},400)
        def do_POST(self):
            """Handle bounded JSON edit and save requests and send the result."""
            if self.path not in ('/api/action','/api/save'):
                self.send_error(404);return
            try:
                n=int(self.headers.get('Content-Length','0'))
                if n<=0 or n>MAX_BODY:
                    raise ValueError('Invalid payload size')
                body=json.loads(self.rfile.read(n))
                with ed.lock:
                    if self.path=='/api/action':res=ed.act(body)
                    else:res=ed.save(body.get('key'),body.get('status'))
                self.respond(res)
            except Exception as exc:self.respond({'error':str(exc)},400)
        def log_message(self,format,*args):
            # Local server: keep console readable
            """Log client errors from the local HTTP server.

            Args:
                format: Logging format string.
                args: Values interpolated by the base handler.

            Returns:
                None.
            """
            if len(args)>1 and (' 4' in str(args[1]) or ' 5' in str(args[1])):
                super().log_message(format,*args)

    print(f'Open http://{host}:{port}/ in a browser ON THIS COMPUTER. Ctrl+C to stop.',flush=True)
    httpd=ThreadingHTTPServer((host,port),Handler)
    try:httpd.serve_forever()
    except KeyboardInterrupt:pass
    finally:httpd.server_close()


def export_results(workspace, output, *, reviewed_only=False, previews=False):
    """Export the saved or original masks using the inference directory layout.

    Args:
        workspace: Directory containing the review manifest and corrections.
        output: Destination directory for group folders and export manifest.
        reviewed_only: Export only reviewed entries if True; default False.
        previews: Generate red overlay PNGs if True; default False.

    Returns:
        List of export records with group, status, output path, and instance count. Writes TIFFs and mito_refinement_export_manifest.csv.
    """
    ws = Path(workspace).expanduser().resolve()
    entries=json.loads((ws/'manifest.json').read_text(encoding='utf-8'))
    output = Path(output).expanduser().resolve()
    count_by_status={}
    for e in entries:
        count_by_status[e['status']]=count_by_status.get(e['status'],0)+1
    print('Review status:',count_by_status)
    if reviewed_only:
        chosen=[e for e in entries if e['status']=='reviewed']
    else:
        chosen=entries
        if count_by_status.get('pending',0) or count_by_status.get('uncertain',0) or count_by_status.get('in_progress',0):
            print('WARNING: exporting some unreviewed/uncertain masks (original or last saved).')
    records=[]
    for e in chosen:
        src=mask_source(ws,e)
        dest=output/f'MitoNet_TEM_manually_refined_{e["group"]}_results'/e['stem']/'mitochondria_instances.tif'
        dest.parent.mkdir(parents=True,exist_ok=True)
        if src.resolve()!=dest.resolve():shutil.copy2(src,dest)
        mask=tifffile.imread(dest)
        if previews:
            original=load_image(Path(e['image']))
            make_red_preview(original,mask,dest.parent/'TEM_segmentation_overlay.png',max_side=1600)
        labels=np.unique(mask)
        count=int(np.count_nonzero(labels))
        records.append(dict(group=e['group'],image_stem=e['stem'],status=e['status'],
                            n_instances=count,mask_path=str(dest),source=str(src)))
        print(f'{e["group"]}/{e["stem"]}: {e["status"]}, {count} objects')
    output.mkdir(parents=True,exist_ok=True)
    with (output/'mito_refinement_export_manifest.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=['group','image_stem','status','n_instances','mask_path','source'])
        writer.writeheader();writer.writerows(records)
    print('\nExported',len(records),'images to',output)
    for group in dict.fromkeys(e['group'] for e in chosen):
        print(f'  {group}: {output/f"MitoNet_TEM_manually_refined_{group}_results"}')
    print('Use each group-specific result folder as --mito-results in cristae inference.')
    print('Original Empanada results were not modified.')
    return records


def main(argv=None):
    """Run initialization, an editor session, or export.

    Args:
        argv: CLI argument strings without the program name, or None for process arguments.

    Returns:
        0 after a successful command; invalid CLI syntax exits via argparse.
    """
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    sub=p.add_subparsers(dest='command',required=True)
    ini=sub.add_parser('init',help='Match TEM TIFFs to existing masks for any number of groups')
    ini.add_argument('--group',dest='groups',nargs=3,action='append',
                     metavar=('NAME','IMAGE_DIR','RESULTS_DIR'),
                     help='Repeat for each group (e.g. --group WT_DN WT_DN_TEM MitoNet_TEM_refined_WT_DN_results)')
    # Backward compatibility: old two-group invocations still work.
    for group in ('eate','late'):
        ini.add_argument(f'--{group}-images',type=Path)
        ini.add_argument(f'--{group}-results',type=Path)
    ini.add_argument('--workspace',type=Path,required=True)
    ini.add_argument('--rebuild',action='store_true',help='Regenerate manifest; backs up nothing')
    sv=sub.add_parser('serve',help='Open local mask editor on 127.0.0.1')
    sv.add_argument('--workspace',type=Path,required=True)
    sv.add_argument('--host',default='127.0.0.1')
    sv.add_argument('--port',type=int,default=8765)
    ex=sub.add_parser('export',help='Generate corrected results folders matching Empanada layout')
    ex.add_argument('--workspace',type=Path,required=True)
    ex.add_argument('--output',type=Path,required=True)
    ex.add_argument('--reviewed-only',action='store_true')
    ex.add_argument('--previews',action='store_true',help='Also generate red segmentation overlays')
    args = p.parse_args(argv)
    if args.command == 'init':
        init_workspace(args.workspace, resolve_groups(args), rebuild=args.rebuild)
    elif args.command == 'serve':
        serve(args.workspace, host=args.host, port=args.port)
    else:
        export_results(args.workspace, args.output, reviewed_only=args.reviewed_only,
                       previews=args.previews)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
