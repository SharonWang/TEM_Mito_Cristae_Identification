#!/usr/bin/env python3
"""Shared 2D TEM and mitochondrial-instance helpers for cristae binary U-Net."""
from __future__ import annotations
import csv
import json
import re
from pathlib import Path
import numpy as np
import tifffile
from scipy import ndimage as ndi
from PIL import Image

TIFF_EXT = {'.tif', '.tiff'}
MAG_13500 = re.compile(r'(?<!\d)13500(?:x|×)?(?!\d)', re.I)

def safe_stem(path: Path, root: Path) -> str:
    """Flatten the relative TIFF stem for the refined mask layout.

    Args:
        path: TIFF Path inside root.
        root: Parent image-tree Path.

    Returns:
        Relative stem string with folder separators replaced by double underscores.
    """
    return path.relative_to(root).with_suffix('').as_posix().replace('/', '__')

def list_pairs(image_root: Path, mito_root: Path, only_13500=True):
    """Match original images with manually refined instance masks.

    Args:
        image_root: Original TIFF directory scanned recursively.
        mito_root: Refined results directory for the same group.
        only_13500: Require a 13500 magnification token when True, the default.

    Returns:
        List of (image Path, mask Path, flattened stem) triples. Missing masks and collisions raise errors.
    """
    image_root, mito_root = Path(image_root), Path(mito_root)
    if not image_root.is_dir():
        raise FileNotFoundError(f'Input TEM directory not found: {image_root}')
    if not mito_root.is_dir():
        raise FileNotFoundError(f'Corrected mitochondria directory not found: {mito_root}')
    found = []
    stems = set()
    for p in sorted(image_root.rglob('*')):
        if not p.is_file() or p.suffix.lower() not in TIFF_EXT:
            continue
        if only_13500 and not MAG_13500.search(p.stem):
            continue
        stem = safe_stem(p, image_root)
        mask = mito_root / stem / 'mitochondria_instances.tif'
        stem_key = stem.casefold()
        if stem_key in stems:
            raise ValueError(f'Multiple TIFFs map to the same output folder: {stem}')
        stems.add(stem_key)
        if not mask.is_file():
            raise FileNotFoundError(f'Missing refined mitochondrial mask for {p}: {mask}')
        found.append((p, mask, stem))
    if not found:
        raise RuntimeError(f'No matching {"13500× " if only_13500 else ""}TEM files found in {image_root}')
    return found

def load_pair(img_path, mito_path):
    """Read and validate a TEM and mask pair.

    Args:
        img_path: Path to a finite numeric 2D grayscale TIFF.
        mito_path: Path to an aligned integer instance TIFF.

    Returns:
        Tuple of the original TEM array and nonnegative instance label array.
    """
    image = tifffile.imread(img_path)
    mito = tifffile.imread(mito_path)
    if image.ndim != 2 or image.dtype.kind not in 'uif' or not np.isfinite(image).all():
        raise ValueError(f'Image must be finite, single-channel grayscale TEM: {img_path}')
    if mito.ndim != 2 or mito.shape != image.shape or mito.dtype.kind not in 'ui':
        raise ValueError(f'Mitochondrial instance mask must match TEM image and have integer labels: {mito_path}')
    if np.any(mito < 0):
        raise ValueError('Negative mitochondrial IDs not supported')
    return image, mito

def gray_uint8(image):
    """Normalize non-uint8 TEM using sampled 0.5th and 99.5th percentiles.

    Args:
        image: Finite 2D grayscale array.

    Returns:
        uint8 grayscale array with matching geometry. uint8 input keeps its values.
    """
    arr = np.asarray(image)
    if arr.dtype == np.uint8:
        return np.ascontiguousarray(arr)
    h,w = arr.shape
    sampled = np.asarray(arr[::max(1,h//1600), ::max(1,w//1600)], dtype=np.float32)
    lo,hi = np.percentile(sampled, [0.5,99.5])
    if hi <= lo:
        return np.zeros(arr.shape, dtype=np.uint8)
    return np.rint(np.clip((np.asarray(arr,dtype=np.float32)-lo)*255.0/(hi-lo),0,255)).astype(np.uint8)

def bbox_for_ids(labels, min_px=1):
    """Find mitochondrial IDs and their bounding boxes.

    Args:
        labels: 2D nonnegative instance mask with background 0.
        min_px: Minimum area in pixels, default 1.

    Returns:
        Yields ID, native (y0, y1, x0, x1) bounds with exclusive upper ends, and area in pixels.
    """
    vals, counts = np.unique(labels, return_counts=True)
    positive = [(int(mid),int(area)) for mid,area in zip(vals,counts) if mid>0 and area>=min_px]
    if not positive: return
    if int(vals[-1]) <= max(100000, len(positive) * 50):
        boxes=ndi.find_objects(labels.astype(np.int32,copy=False))
        for mid,area in positive:
            if mid>len(boxes) or boxes[mid-1] is None: continue
            yy,xx=boxes[mid-1]
            yield mid,(yy.start,yy.stop,xx.start,xx.stop),area
    else:
        # Sparse unusually large IDs: one pass via scipy ndimage unique index grouping.
        coords=np.argwhere(labels>0)
        mids=labels[labels>0]
        order=np.argsort(mids,kind='stable'); coords=coords[order]; mids=mids[order]
        uniq,starts,cts=np.unique(mids,return_index=True,return_counts=True)
        for mid,s,n in zip(uniq,starts,cts):
            if int(n)<min_px: continue
            pos=coords[s:s+n]
            yield int(mid),(int(pos[:,0].min()),int(pos[:,0].max())+1,
                            int(pos[:,1].min()),int(pos[:,1].max())+1),int(n)

def make_preview(gray, mito_mask, cristae_mask=None):
    """Render a grayscale TEM with colored mask annotations.

    Args:
        gray: 2D uint8 image.
        mito_mask: Aligned boolean parent mask.
        cristae_mask: Optional aligned binary cristae mask.

    Returns:
        RGB Pillow image with the mito outline and optional cristae overlay.
    """
    rgb = np.stack([gray,gray,gray],axis=-1).copy()
    boundary = mito_mask.astype(bool) & ~ndi.binary_erosion(mito_mask.astype(bool))
    rgb[boundary] = (255,210,25)
    if cristae_mask is not None:
        yy = np.asarray(cristae_mask)>0
        rgb[yy] = np.rint(0.35*rgb[yy]+0.65*np.array([40,220,208])).astype(np.uint8)
    return Image.fromarray(rgb, mode='RGB')

def write_json(path, value):
    """Atomically replace a JSON record through a temporary sibling.

    Args:
        path: Output path.
        value: JSON serializable value.

    Returns:
        None. Writes UTF-8 JSON and creates missing parent directories.
    """
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.tmp')
    temp.write_text(json.dumps(value,indent=2),encoding='utf-8')
    temp.replace(path)

def load_pixel_sizes(path):
    """Read positive per-image pixel sizes.

    Args:
        path: CSV with group, image and pixel_size_nm, or None.

    Returns:
        Map from (group, filename or relative TIFF path) to nm/pixel. None gives an empty map.
    """
    if path is None:
        return {}
    mp={}
    with Path(path).open(newline='',encoding='utf-8-sig') as f:
        reader=csv.DictReader(f)
        if not reader.fieldnames or not {'group','image','pixel_size_nm'}.issubset(reader.fieldnames):
            raise ValueError('Calibration CSV must have group,image,pixel_size_nm')
        for row in reader:
            key=(row['group'].strip(),row['image'].strip().replace(chr(92), '/'))
            if not all(key): raise ValueError('Calibration must include group and image')
            if key in mp: raise ValueError(f'Duplicate calibration: {key}')
            s=float(row['pixel_size_nm'])
            if not np.isfinite(s) or s<=0: raise ValueError(f'Invalid pixel size: {key}')
            mp[key]=s
    if not mp:
        raise ValueError('Calibration CSV has no data rows')
    return mp

def skeleton_length_px(binary):
    """Estimate the length of a 2D cristae skeleton.

    Args:
        binary: Two-dimensional cristae foreground mask.

    Returns:
        Length in pixels using weights of 1 and sqrt(2) for axial and diagonal links.
    """
    from skimage.morphology import skeletonize
    s=skeletonize(np.asarray(binary,dtype=bool))
    hv=(np.count_nonzero(s[:,:-1] & s[:,1:])+
        np.count_nonzero(s[:-1,:] & s[1:,:]))
    diag=(np.count_nonzero(s[:-1,:-1] & s[1:,1:])+
          np.count_nonzero(s[1:,:-1] & s[:-1,1:]))
    return float(hv+np.sqrt(2)*diag)

def filtered_components(binary, minimum=3):
    """Remove small 8-connected components.

    Args:
        binary: Two-dimensional foreground mask.
        minimum: Minimum component size in pixels, default 3.

    Returns:
        Tuple of retained boolean mask and connected-component count.
    """
    if minimum<=1:
        return np.asarray(binary,dtype=bool), int(ndi.label(binary,structure=np.ones((3,3),dtype=np.uint8))[1])
    labeled,n=ndi.label(binary,structure=np.ones((3,3),dtype=np.uint8))
    counts=np.bincount(labeled.ravel())
    keep=counts>=minimum; keep[0]=False
    out=keep[labeled]
    # These are connected components, not necessarily biological cristae.
    return out,int(np.count_nonzero(keep))
