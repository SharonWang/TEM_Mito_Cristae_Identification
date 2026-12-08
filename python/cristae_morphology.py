#!/usr/bin/env python3
"""Measure 2D cristae geometry from *existing* binary U-Net predictions.

No neural-network inference is performed. Original images, predictions and refined
mitochondrial masks are READ ONLY. Only 13500x TEM images are included by default,
using the exact filename matching logic of the accompanying cristae_common.py.

Metrics describe segmented 2D *cristae profiles*, NOT individual 3D cristae.
Width, spacing, branches and tortuosity require image-level annotation QC.
"""
from __future__ import annotations

import argparse
import csv
import math
import re
import traceback
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.morphology import skeletonize

from .cristae_common import list_pairs, bbox_for_ids, load_pixel_sizes

# This is the same edge-counting definition used in cristae_common.skeleton_length_px.
# In the presence of junctions or 90-degree corners, the raw 8-neighbor formula may
# count redundant diagonal edges; the graph length below suppresses those edges.
SQRT2 = math.sqrt(2.0)
EDGES = ((1, 0), (0, 1), (1, 1), (1, -1))


def write_csv(path, rows, fields):
    """Write an ordered CSV table.

    Args:
        path: Destination CSV path.
        rows: Iterable of records.
        fields: Ordered column names.

    Returns:
        None. Creates parent directories and writes UTF-8 CSV.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def mean_or_nan(values):
    """Compute the mean of finite values.

    Args:
        values: Iterable of numbers or None.

    Returns:
        Float mean or NaN if there are no finite values.
    """
    good = [float(x) for x in values if x is not None and np.isfinite(float(x))]
    return float(np.mean(good)) if good else np.nan


def median_or_nan(values):
    """Compute the median of finite values.

    Args:
        values: Iterable of numbers or None.

    Returns:
        Float median or NaN if there are no finite values.
    """
    good = [float(x) for x in values if x is not None and np.isfinite(float(x))]
    return float(np.median(good)) if good else np.nan


def sdev_or_nan(values):
    """Compute the population standard deviation of finite values.

    Args:
        values: Iterable of numbers or None.

    Returns:
        Float standard deviation or NaN if there are no finite values.
    """
    good = [float(x) for x in values if x is not None and np.isfinite(float(x))]
    return float(np.std(good, ddof=0)) if good else np.nan


def native_skeleton_length(sk):
    """Count axial and diagonal links using the prediction convention.

    Args:
        sk: Boolean 2D skeleton mask.

    Returns:
        Length in pixels, weighting axial edges by 1 and diagonals by sqrt(2).
    """
    return float(
        np.count_nonzero(sk[:, :-1] & sk[:, 1:])
        + np.count_nonzero(sk[:-1, :] & sk[1:, :])
        + SQRT2 * np.count_nonzero(sk[:-1, :-1] & sk[1:, 1:])
        + SQRT2 * np.count_nonzero(sk[1:, :-1] & sk[:-1, 1:])
    )


def make_graph(sk):
    """Build a pixel-center skeleton graph without redundant corner diagonals.

    Args:
        sk: Boolean 2D skeleton mask.

    Returns:
        Tuple of (row, column) coordinates, weighted adjacency lists and edge length sum in pixels.
    """
    coords = np.argwhere(sk)
    index = {tuple(map(int, yx)): i for i, yx in enumerate(coords)}
    adjacency = [[] for _ in range(len(coords))]
    lengths = []
    for i, (y, x) in enumerate(coords):
        y, x = int(y), int(x)
        for dy, dx in EDGES:
            j = index.get((y + dy, x + dx))
            if j is None:
                continue
            if dy and dx and ( (y + dy, x) in index or (y, x + dx) in index ):
                continue
            length = SQRT2 if (dy and dx) else 1.0
            adjacency[i].append((j, length))
            adjacency[j].append((i, length))
            lengths.append(length)
    return coords, adjacency, float(sum(lengths))


def graph_components(adjacency):
    """Find connected components in the skeleton graph.

    Args:
        adjacency: Lists of (node index, edge length) neighbors for each node.

    Returns:
        List of components, each a list of node indices.
    """
    seen = set()
    components = []
    for i in range(len(adjacency)):
        if i in seen:
            continue
        todo = [i]
        seen.add(i)
        nodes = []
        while todo:
            v = todo.pop()
            nodes.append(v)
            for nbr, _ in adjacency[v]:
                if nbr not in seen:
                    seen.add(nbr)
                    todo.append(nbr)
        components.append(nodes)
    return components


def orientations_from_skeleton(sk, deg, radius=5, max_samples=3000):
    """Estimate local axial orientation by PCA on the skeleton.

    Args:
        sk: Boolean 2D skeleton mask.
        deg: Aligned graph degree array.
        radius: Neighborhood radius in pixels, default 5.
        max_samples: Maximum candidate samples, default 3000.

    Returns:
        Tuple of axial coherence, direction in degrees from image x, valid and candidate sample counts.
    """
    candidate = np.argwhere(sk & (deg == 2))
    if len(candidate) > max_samples:
        candidate = candidate[np.linspace(0, len(candidate)-1, max_samples, dtype=int)]
    h, w = sk.shape
    angles = []
    for y, x in candidate:
        y, x = int(y), int(x)
        y0, y1 = max(0, y-radius), min(h, y+radius+1)
        x0, x1 = max(0, x-radius), min(w, x+radius+1)
        loc = np.argwhere(sk[y0:y1, x0:x1])
        if len(loc) < 4:
            continue
        loc = loc.astype(float)
        loc[:, 0] += y0-y
        loc[:, 1] += x0-x
        cov = np.cov(loc.T, ddof=0)
        eigvals, eigvecs = np.linalg.eigh(cov)
        if eigvals[-1] <= 0 or (eigvals[-1] - eigvals[0]) / eigvals[-1] < 0.55:
            continue
        tangent = eigvecs[:, -1]
        # x is second coordinate; y is first. Theta is relative to image x-axis.
        angles.append(math.atan2(tangent[0], tangent[1]))
    if not angles:
        return np.nan, np.nan, 0, len(candidate)
    z = np.mean(np.exp(2j * np.asarray(angles)))
    coherence = float(np.abs(z))
    axis_deg = float(np.degrees(np.angle(z) / 2.0)) if coherence > 1e-8 else np.nan
    return coherence, axis_deg, len(angles), len(candidate)


def spacing_between_components(labels, n_components, maximum_components=150):
    """Measure nearest distinct-component boundary pixel distances.

    Args:
        labels: 2D connected-component labels, numbered 1 to n_components.
        n_components: Number of nonzero components.
        maximum_components: Maximum components eligible for spacing, default 150.

    Returns:
        Mean and population SD in pixels, plus number of measured components.
    """
    if n_components < 2 or n_components > maximum_components:
        return np.nan, np.nan, 0
    boundaries = []
    for idx in range(1, n_components + 1):
        region = labels == idx
        boundary = region & ~ndi.binary_erosion(region, border_value=0)
        boundaries.append(np.argwhere(boundary).astype(np.float32))
    nearest = []
    for i, coords in enumerate(boundaries):
        if not len(coords):
            continue
        other = np.concatenate([v for j, v in enumerate(boundaries) if j != i and len(v)], axis=0)
        if not len(other):
            continue
        dist, _ = cKDTree(other).query(coords, k=1, workers=1)
        nearest.append(float(np.min(dist)))
    return mean_or_nan(nearest), sdev_or_nan(nearest), len(nearest)


def measure_instance(
    parent, predicted, *, orientation_radius=5, max_orientation_samples=3000,
    min_path_length_px=8.0, max_spacing_components=150,
):
    """Measure 2D cristae profiles clipped to one parent ROI.

    Args:
        parent: Boolean 2D mitochondrial region crop.
        predicted: Aligned binary cristae prediction crop.
        orientation_radius: Local PCA radius in pixels, default 5.
        max_orientation_samples: Maximum sampled points, default 3000.
        min_path_length_px: Minimum unbranched path length, default 8 pixels.
        max_spacing_components: Maximum components eligible for spacing, default 150.

    Returns:
        Dictionary of pixel metrics, ratios, counts, and angles. Unavailable values are NaN.
    """
    parent = np.asarray(parent, dtype=bool)
    predicted = np.asarray(predicted)
    if parent.ndim != 2 or parent.shape != predicted.shape:
        raise ValueError('Parent and predicted masks must be aligned 2D arrays')
    area = int(parent.sum())
    cr = (predicted > 0) & parent
    cr_area = int(cr.sum())
    occupancy = 100.0 * cr_area / area if area else np.nan
    labels, nc = ndi.label(cr, structure=np.ones((3,3), dtype=np.uint8))
    # All predicted components are retained; predictor already filtered tiny areas.
    component_sizes = np.bincount(labels.ravel())[1:] if nc else np.array([], dtype=int)
    result = dict(
        cristae_area_px=cr_area,
        cristae_occupancy_percent=occupancy,
        cristae_component_count=int(nc),
        cristae_component_area_mean_px=mean_or_nan(component_sizes),
        cristae_component_area_median_px=median_or_nan(component_sizes),
    )
    if cr_area == 0:
        result.update(cristae_skeleton_length_px=0.0, cristae_skeleton_length_graph_px=0.0)
        result.update({k: np.nan for k in (
            'cristae_mean_width_px','cristae_median_width_px','cristae_width_sd_px',
            'cristae_width_cv','cristae_alignment_score','cristae_alignment_axis_deg',
            'cristae_mean_tortuosity','cristae_median_tortuosity',
            'cristae_mean_spacing_px','cristae_spacing_sd_px',
            'cristae_mean_profile_length_px','cristae_median_profile_length_px',
        )})
        result.update(cristae_branchpoint_pixels=0, cristae_branchpoint_clusters=0,
                      cristae_endpoint_count=0, cristae_valid_tortuosity_paths=0,
                      cristae_valid_orientation_samples=0, cristae_candidate_orientation_samples=0,
                      cristae_spacing_components_measured=0, cristae_width_samples=0)
        return result

    skeleton = skeletonize(cr)
    coords, adj, graph_length = make_graph(skeleton)
    degrees = np.array([len(v) for v in adj], dtype=np.int16)
    branch = np.zeros(skeleton.shape, dtype=bool)
    if len(coords):
        branch[coords[degrees >= 3, 0], coords[degrees >= 3, 1]] = True
    clustered = int(ndi.label(branch, structure=np.ones((3,3), dtype=np.uint8))[1])
    endpoint_count = int(np.count_nonzero(degrees == 1))
    dist = ndi.distance_transform_edt(np.pad(cr, 1, constant_values=False))[1:-1, 1:-1]
    # Exclude branch pixels for width: overlapping profiles can broaden widths.
    samples = dist[skeleton & ~branch] * 2.0
    widths = samples[np.isfinite(samples)]

    coherence, axis_deg, n_valid_angle, n_candidate_angle = orientations_from_skeleton(
        skeleton, np.where(skeleton, 0, -1).astype(np.int16)
        if not len(coords) else _degree_image(coords, degrees, skeleton.shape),
        radius=orientation_radius, max_samples=max_orientation_samples)

    tortuosity = []
    path_lengths = []
    for nodes in graph_components(adj):
        if len(nodes) < 2:
            continue
        ds = [len(adj[i]) for i in nodes]
        endpoints = [idx for idx in nodes if len(adj[idx]) == 1]
        # Only simple unbranched, non-loop candidate profiles.
        if max(ds) > 2 or len(endpoints) != 2:
            continue
        indices = set(nodes)
        length = sum(weight for i in nodes for j, weight in adj[i] if j in indices) / 2.0
        if length < min_path_length_px:
            continue
        p1, p2 = coords[endpoints[0]], coords[endpoints[1]]
        direct = float(np.linalg.norm(p1.astype(float)-p2.astype(float)))
        if direct <= 0:
            continue
        tortuosity.append(max(1.0, length/direct))
        path_lengths.append(length)

    spacing_mean, spacing_sd, spacing_n = spacing_between_components(
        labels, nc, maximum_components=max_spacing_components)

    result.update(
        cristae_skeleton_length_px=native_skeleton_length(skeleton),
        cristae_skeleton_length_graph_px=graph_length,
        cristae_mean_width_px=mean_or_nan(widths),
        cristae_median_width_px=median_or_nan(widths),
        cristae_width_sd_px=sdev_or_nan(widths),
        cristae_width_cv=(sdev_or_nan(widths)/mean_or_nan(widths)
                          if len(widths) and mean_or_nan(widths) > 0 else np.nan),
        cristae_width_samples=len(widths),
        cristae_alignment_score=coherence,
        cristae_alignment_axis_deg=axis_deg,
        cristae_valid_orientation_samples=n_valid_angle,
        cristae_candidate_orientation_samples=n_candidate_angle,
        cristae_mean_tortuosity=mean_or_nan(tortuosity),
        cristae_median_tortuosity=median_or_nan(tortuosity),
        cristae_valid_tortuosity_paths=len(tortuosity),
        cristae_mean_profile_length_px=mean_or_nan(path_lengths),
        cristae_median_profile_length_px=median_or_nan(path_lengths),
        cristae_branchpoint_pixels=int(np.count_nonzero(degrees >= 3)),
        cristae_branchpoint_clusters=clustered,
        cristae_endpoint_count=endpoint_count,
        cristae_mean_spacing_px=spacing_mean,
        cristae_spacing_sd_px=spacing_sd,
        cristae_spacing_components_measured=spacing_n,
    )
    return result


def _degree_image(coords, degrees, shape):
    """Rasterize graph degrees.

    Args:
        coords: N by 2 array of skeleton (row, column) positions.
        degrees: One degree per coordinate.
        shape: Output image shape.

    Returns:
        2D int16 array with -1 at non-skeleton pixels.
    """
    image = np.full(shape, -1, dtype=np.int16)
    if len(coords):
        image[coords[:,0], coords[:,1]] = degrees
    return image


PRIMARY_FIELDS = [
    'group','image','mouse_id','mito_id','mito_area_px','mito_area_um2','pixel_size_nm',
    'cristae_area_px','cristae_area_um2','cristae_occupancy_percent',
    'cristae_skeleton_length_px','cristae_skeleton_length_um','cristae_length_density_per_um',
    'cristae_skeleton_length_graph_px','cristae_skeleton_length_graph_um',
    'cristae_length_density_graph_per_um',
    'cristae_mean_width_px','cristae_median_width_px','cristae_width_sd_px',
    'cristae_mean_width_nm','cristae_median_width_nm','cristae_width_sd_nm','cristae_width_cv','cristae_width_samples',
    'cristae_alignment_score','cristae_alignment_axis_deg',
    'cristae_valid_orientation_samples','cristae_candidate_orientation_samples',
    'cristae_mean_tortuosity','cristae_median_tortuosity','cristae_valid_tortuosity_paths',
    'cristae_mean_spacing_px','cristae_spacing_sd_px','cristae_mean_spacing_nm',
    'cristae_spacing_sd_nm','cristae_spacing_components_measured',
    'cristae_component_count','cristae_component_density_per_um2',
    'cristae_component_area_mean_px','cristae_component_area_median_px',
    'cristae_mean_profile_length_px','cristae_median_profile_length_px',
    'cristae_mean_profile_length_um','cristae_median_profile_length_um',
    'cristae_branchpoint_pixels','cristae_branchpoint_clusters','cristae_branch_density_per_um2',
    'cristae_endpoint_count','cristae_endpoint_density_per_um2',
    'mito_touches_image_border','cristae_touches_mito_boundary',
    'cristae_boundary_contact_pixels',
    'qc_cristae_empty','qc_spacing_unavailable','qc_tortuosity_unavailable',
    'qc_orientation_unavailable','qc_width_unavailable',
]

IMAGE_FIELDS = [
    'group','image','mouse_id','n_mito','n_cristae_positive_mito','n_empty_mito',
    'total_mito_area_px','total_cristae_area_px','area_weighted_cristae_occupancy_percent',
    'total_cristae_skeleton_length_px','length_density_px_inverse',
    'total_cristae_skeleton_length_graph_px','length_density_graph_px_inverse',
    'median_mito_cristae_occupancy_percent','median_mito_cristae_mean_width_px',
    'median_mito_cristae_alignment_score','median_mito_cristae_mean_tortuosity',
    'median_mito_cristae_mean_spacing_px','pixel_size_nm',
    'total_mito_area_um2','total_cristae_area_um2',
    'length_density_per_um','length_density_graph_per_um',
]

MOUSE_FIELDS = ['group','mouse_id','n_images','n_mito',
                'total_mito_area_um2','total_cristae_area_um2',
                'area_weighted_cristae_occupancy_percent',
                'length_density_per_um','length_density_graph_per_um',
                'median_image_cristae_occupancy_percent',
                'median_image_cristae_mean_width_nm',
                'median_image_cristae_alignment_score',
                'median_image_cristae_mean_tortuosity',
                'median_image_cristae_mean_spacing_nm']


def load_sample_map(path):
    """Read biological sample identifiers.

    Args:
        path: CSV with group, image and mouse_id, or None.

    Returns:
        Mapping from (group, filename or relative TIFF path) to mouse ID.
    """
    if not path:
        return {}
    result = {}
    with Path(path).open(newline='', encoding='utf-8-sig') as f:
        rd = csv.DictReader(f)
        if not rd.fieldnames or not {'group','image','mouse_id'}.issubset(rd.fieldnames):
            raise ValueError('sample-map CSV must have group,image,mouse_id')
        for row in rd:
            key = (row['group'].strip(), row['image'].strip().replace('\\', '/'))
            if not all(key):
                raise ValueError('Sample map rows require group and image')
            if not row['mouse_id'].strip() or key in result:
                raise ValueError(f'Duplicate/empty mouse_id for {key}')
            result[key] = row['mouse_id'].strip()
    return result


def calibration_from_existing(csv_file):
    """Reuse a single verified scale from the prediction CSV.

    Args:
        csv_file: Path to the existing per-image prediction table.

    Returns:
        Scale in nm/pixel or None when absent. Conflicting scales raise ValueError.
    """
    csv_file = Path(csv_file)
    if not csv_file.is_file():
        return None
    with csv_file.open(newline='', encoding='utf-8-sig') as f:
        rd = csv.DictReader(f)
        if not rd.fieldnames or 'pixel_size_nm' not in rd.fieldnames:
            return None
        values = set()
        for row in rd:
            s = (row.get('pixel_size_nm') or '').strip()
            if s:
                v = float(s)
                if not np.isfinite(v) or v <= 0:
                    raise ValueError(f'Invalid pixel calibration in {csv_file}: {s}')
                values.add(v)
        if len(values) > 1:
            raise ValueError(f'Multiple pixel size values within one image: {csv_file}')
        return next(iter(values)) if values else None


def add_physical_units(row, nm):
    """Convert pixel geometry into physical units.

    Args:
        row: Per-mito measurement dictionary with positive parent area.
        nm: Pixel size in nm/pixel or None.

    Returns:
        The updated row with nm, µm and µm² fields, or blanks when uncalibrated.
    """
    area = row['mito_area_px']
    if not nm:
        row.update({key:'' for key in (
            'mito_area_um2','cristae_area_um2','cristae_skeleton_length_um',
            'cristae_length_density_per_um','cristae_skeleton_length_graph_um',
            'cristae_length_density_graph_per_um','cristae_mean_width_nm',
            'cristae_median_width_nm','cristae_width_sd_nm',
            'cristae_mean_spacing_nm','cristae_spacing_sd_nm',
            'cristae_mean_profile_length_um','cristae_median_profile_length_um',
            'cristae_component_density_per_um2','cristae_branch_density_per_um2',
            'cristae_endpoint_density_per_um2',
        )})
    else:
        um=nm/1000.0
        um2=um*um
        row.update(
            mito_area_um2=area*um2,
            cristae_area_um2=row['cristae_area_px']*um2,
            cristae_skeleton_length_um=row['cristae_skeleton_length_px']*um if np.isfinite(row['cristae_skeleton_length_px']) else np.nan,
            cristae_length_density_per_um=(row['cristae_skeleton_length_px']/(area*um)
                                           if area and np.isfinite(row['cristae_skeleton_length_px']) else np.nan),
            cristae_skeleton_length_graph_um=row['cristae_skeleton_length_graph_px']*um if np.isfinite(row['cristae_skeleton_length_graph_px']) else np.nan,
            cristae_length_density_graph_per_um=(row['cristae_skeleton_length_graph_px']/(area*um)
                                                 if area and np.isfinite(row['cristae_skeleton_length_graph_px']) else np.nan),
            cristae_component_density_per_um2=row['cristae_component_count']/(area*um2),
            cristae_branch_density_per_um2=row['cristae_branchpoint_clusters']/(area*um2),
            cristae_endpoint_density_per_um2=row['cristae_endpoint_count']/(area*um2),
        )
        for key in ('cristae_mean_width','cristae_median_width','cristae_width_sd',
                    'cristae_mean_spacing','cristae_spacing_sd'):
            val=row[key+'_px']
            row[key+'_nm']=val*nm if np.isfinite(val) else np.nan
        for key in ('cristae_mean_profile_length','cristae_median_profile_length'):
            val=row[key+'_px']
            row[key+'_um']=val*um if np.isfinite(val) else np.nan
    row['pixel_size_nm']=nm if nm else ''
    return row


def summarize_image(rows, group, image, mouse, nm):
    """Aggregate mitochondrial profile measurements within one image.

    Args:
        rows: Per-mito measurement dictionaries.
        group: Study group name.
        image: Image identifier.
        mouse: Mouse ID or empty string.
        nm: Image calibration in nm/pixel or None.

    Returns:
        Image summary dictionary with counts, weighted occupancy, medians and densities.
    """
    a=sum(int(r['mito_area_px']) for r in rows)
    b=sum(int(r['cristae_area_px']) for r in rows)
    length=sum(float(r['cristae_skeleton_length_px']) for r in rows if np.isfinite(r['cristae_skeleton_length_px']))
    length_g=sum(float(r['cristae_skeleton_length_graph_px']) for r in rows if np.isfinite(r['cristae_skeleton_length_graph_px']))
    vals = dict(group=group,image=image,mouse_id=mouse or '',n_mito=len(rows),
                n_cristae_positive_mito=sum(r['cristae_area_px']>0 for r in rows),
                n_empty_mito=sum(r['cristae_area_px']==0 for r in rows),
                total_mito_area_px=a,total_cristae_area_px=b,
                area_weighted_cristae_occupancy_percent=100*b/a if a else np.nan,
                total_cristae_skeleton_length_px=length,
                length_density_px_inverse=length/a if a else np.nan,
                total_cristae_skeleton_length_graph_px=length_g,
                length_density_graph_px_inverse=length_g/a if a else np.nan,
                median_mito_cristae_occupancy_percent=median_or_nan(r['cristae_occupancy_percent'] for r in rows),
                median_mito_cristae_mean_width_px=median_or_nan(r['cristae_mean_width_px'] for r in rows),
                median_mito_cristae_alignment_score=median_or_nan(r['cristae_alignment_score'] for r in rows),
                median_mito_cristae_mean_tortuosity=median_or_nan(r['cristae_mean_tortuosity'] for r in rows),
                median_mito_cristae_mean_spacing_px=median_or_nan(r['cristae_mean_spacing_px'] for r in rows),
                pixel_size_nm=nm or '',
                total_mito_area_um2=a*(nm/1000)**2 if nm else '',
                total_cristae_area_um2=b*(nm/1000)**2 if nm else '',
                length_density_per_um=length/(a*(nm/1000)) if a and nm else '',
                length_density_graph_per_um=length_g/(a*(nm/1000)) if a and nm else '')
    return vals


def summarize_mouse(images, group, mouse_id):
    """Aggregate image summaries per mouse and group.

    Args:
        images: Nonempty list of image summary rows.
        group: Study group name.
        mouse_id: Biological sample identifier.

    Returns:
        Summary dictionary with image and mitochondrial counts, medians, calibrated totals and densities.
    """
    if not images:
        raise ValueError('Cannot summarize empty mouse sample')
    a=sum(float(v['total_mito_area_um2']) for v in images if v['total_mito_area_um2']!='')
    b=sum(float(v['total_cristae_area_um2']) for v in images if v['total_cristae_area_um2']!='')
    lengths_um=[]
    lengths_g_um=[]
    for v in images:
        nm = float(v['pixel_size_nm']) if v['pixel_size_nm']!='' else None
        if nm:
            lengths_um.append(float(v['total_cristae_skeleton_length_px'])*nm/1000)
            lengths_g_um.append(float(v['total_cristae_skeleton_length_graph_px'])*nm/1000)
    fully_calibrated = all(v['pixel_size_nm'] != '' for v in images)
    return dict(
        group=group,mouse_id=mouse_id,n_images=len(images),n_mito=sum(int(v['n_mito']) for v in images),
        total_mito_area_um2=a if fully_calibrated else '',
        total_cristae_area_um2=b if fully_calibrated else '',
        area_weighted_cristae_occupancy_percent=(100*b/a if fully_calibrated and a else ''),
        length_density_per_um=sum(lengths_um)/a if fully_calibrated and a else '',
        length_density_graph_per_um=sum(lengths_g_um)/a if fully_calibrated and a else '',
        median_image_cristae_occupancy_percent=median_or_nan(v['area_weighted_cristae_occupancy_percent'] for v in images),
        median_image_cristae_mean_width_nm=median_or_nan(
            (v['median_mito_cristae_mean_width_px']*float(v['pixel_size_nm'])
             if v['pixel_size_nm']!='' else np.nan) for v in images),
        median_image_cristae_alignment_score=median_or_nan(v['median_mito_cristae_alignment_score'] for v in images),
        median_image_cristae_mean_tortuosity=median_or_nan(v['median_mito_cristae_mean_tortuosity'] for v in images),
        median_image_cristae_mean_spacing_nm=median_or_nan(
            (v['median_mito_cristae_mean_spacing_px']*float(v['pixel_size_nm'])
             if v['pixel_size_nm']!='' else np.nan) for v in images),
    )


def parser():
    """Return the argument parser for saved-mask cristae morphology."""
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--source',nargs=3,action='append',required=True,metavar=('GROUP','TEM_IMAGES','REFINED_MITO_RESULTS'))
    p.add_argument('--predictions',required=True,type=Path,help='Existing predict_binary_cristae.py --output directory')
    p.add_argument('--output',required=True,type=Path,help='Separate destination; existing predictions remain untouched')
    p.add_argument('--pixel-size-map',type=Path,help='CSV: group,image,pixel_size_nm')
    p.add_argument('--pixel-size-nm',type=float,help='Constant calibration; only if all images really share it')
    p.add_argument('--sample-map',type=Path,help='CSV group,image,mouse_id; enables per-mouse summaries')
    p.add_argument('--min-mito-px',type=int,default=50)
    p.add_argument('--orientation-radius',type=int,default=5,help='Radius of local skeleton PCA neighborhood')
    p.add_argument('--max-orientation-samples',type=int,default=3000)
    p.add_argument('--min-path-length-px',type=float,default=8.0)
    p.add_argument('--max-spacing-components',type=int,default=150)
    p.add_argument('--overwrite',action='store_true',help='Overwrite existing extended CSV outputs')
    return p


def main(argv=None):
    """Validate CLI settings and run morphology.

    Args:
        argv: Argument strings or None for process arguments.

    Returns:
        0 on success; 1 for image errors. Invalid settings exit through argparse.
    """
    p = parser()
    a = p.parse_args(argv)
    if a.pixel_size_map is not None and a.pixel_size_nm is not None:
        p.error('Supply one calibration method, not both')
    if a.pixel_size_nm is not None and (not np.isfinite(a.pixel_size_nm) or a.pixel_size_nm<=0):p.error('Invalid pixel-size-nm')
    if a.min_mito_px<1 or a.orientation_radius<2 or a.max_orientation_samples<1 or not np.isfinite(a.min_path_length_px) or a.min_path_length_px<=0 or a.max_spacing_components<2:
        p.error('Invalid analysis parameters')
    return run_morphology(a)


def run_morphology(a):
    """Write extended 2D cristae morphology tables from saved masks.

    Args:
        a: Parsed options including source triples, prediction and output Paths,
           optional calibration and sample maps, and morphology thresholds.

    Returns:
        0 if all images succeed, 1 on image errors. Writes per-mito and image CSVs,
        optional mouse summaries, and an error CSV. Input masks are read only.
    """
    if not a.predictions.is_dir():
        raise FileNotFoundError(f'Predictions directory not found: {a.predictions}')
    output = a.output.resolve()
    input_roots = [a.predictions, *(Path(path) for group in a.source for path in group[1:])]
    if any(root.resolve() == output or root.resolve() in output.parents for root in input_roots):
        raise ValueError('--output must be outside the predictions, image, and refined mask trees')
    pixel_map = load_pixel_sizes(a.pixel_size_map)
    sample_map = load_sample_map(a.sample_map)
    planned = []
    seen_groups = set()
    for group, image_root, mask_root in a.source:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', group) or group.casefold() in seen_groups:
            raise ValueError(f'Invalid or duplicate group name: {group!r}')
        seen_groups.add(group.casefold())
        pairs = list_pairs(Path(image_root), Path(mask_root), only_13500=True)
        directory = f'Cristae_binary_{group}_13500_results'
        counts = Counter(image.name for image, _, _ in pairs)
        for image_path, mito_path, stem in pairs:
            relative = image_path.relative_to(image_root).as_posix()
            planned.append((group, directory, image_path, mito_path, stem, relative,
                            counts[image_path.name] == 1))
    if not a.overwrite:
        reports = [output / directory / stem / 'per_mito_cristae_extended.csv'
                   for _, directory, _, _, stem, _, _ in planned]
        reports.extend(output / name for name in (
            'all_per_mito_cristae_extended.csv', 'per_image_cristae_summary.csv',
            'per_mouse_cristae_summary.csv', 'morphology_errors.csv',
        ))
        for report in reports:
            if report.exists():
                raise FileExistsError(f'Existing morphology report: {report}; use --overwrite or a new output')
    output.mkdir(parents=True, exist_ok=True)
    all_rows, image_rows, errors = [], [], []
    for group, directory, image_path, mito_path, stem, image_file, unique in planned:
        source_dir=a.predictions / directory / stem
        source_pred=source_dir/'cristae_binary.tif'
        csv_file=source_dir/'per_mito_cristae.csv'
        out_dir=output / directory / stem
        out_csv=out_dir/'per_mito_cristae_extended.csv'
        print(f'[{group}] {image_file}',flush=True)
        try:
            if not source_pred.is_file():
                raise FileNotFoundError(f'Missing cristae binary prediction: {source_pred}')
            with tifffile.TiffFile(image_path) as tf:
                imshape=tuple(tf.series[0].shape)
            mito=tifffile.imread(mito_path)
            cr=tifffile.imread(source_pred)
            if mito.ndim!=2 or cr.ndim!=2 or imshape!=mito.shape or mito.shape!=cr.shape:
                raise ValueError(f'Image, mito, cristae shape mismatch: {imshape}/{mito.shape}/{cr.shape}')
            if mito.dtype.kind not in 'ui' or (mito < 0).any() or cr.dtype.kind not in 'bu':
                raise ValueError('Mito must contain nonnegative integer IDs; cristae must be binary uint8/bool TIFF')
            if int(cr.min()) < 0 or int(cr.max()) > 1:
                raise ValueError(f'Expected binary cristae TIFF with values 0,1: {source_pred}')
            if a.pixel_size_map:
                nm = pixel_map.get((group, image_file))
                if nm is None and unique:
                    nm = pixel_map.get((group, image_path.name))
                if nm is None:raise ValueError(f'Missing calibration for {group},{image_file}')
            else:
                nm = a.pixel_size_nm or calibration_from_existing(csv_file)
            mouse_id = sample_map.get((group, image_file), '')
            if not mouse_id and unique:
                mouse_id = sample_map.get((group, image_path.name), '')
            if a.sample_map and not mouse_id:
                raise ValueError(f'Missing mouse_id in sample map for {group},{image_file}')
            items=[]
            for mid, box, area in bbox_for_ids(mito,a.min_mito_px):
                y0,y1,x0,x1=box
                parent=(mito[y0:y1,x0:x1]==mid)
                predict=cr[y0:y1,x0:x1]
                result = measure_instance(
                    parent, predict, orientation_radius=a.orientation_radius,
                    max_orientation_samples=a.max_orientation_samples,
                    min_path_length_px=a.min_path_length_px,
                    max_spacing_components=a.max_spacing_components,
                )
                # Detect cristae at an image boundary (e.g., possible clipping artifact).
                contact_mask=parent & ~ndi.binary_erosion(parent, border_value=0)
                touch=int(np.count_nonzero((predict>0) & contact_mask))
                boundary=(y0==0 and parent[0].any()) or (y1==imshape[0] and parent[-1].any()) or (x0==0 and parent[:,0].any()) or (x1==imshape[1] and parent[:,-1].any())
                row=dict(group=group,image=image_file,mouse_id=mouse_id,mito_id=mid,mito_area_px=area,**result)
                row.update(mito_touches_image_border=bool(boundary),
                           cristae_touches_mito_boundary=bool(touch),
                           cristae_boundary_contact_pixels=touch,
                           qc_cristae_empty=(result['cristae_area_px']==0),
                           qc_spacing_unavailable=(result['cristae_spacing_components_measured']==0),
                           qc_tortuosity_unavailable=(result['cristae_valid_tortuosity_paths']==0),
                           qc_orientation_unavailable=(result['cristae_valid_orientation_samples']==0),
                           qc_width_unavailable=(result['cristae_width_samples']==0))
                add_physical_units(row,nm)
                items.append(row)
            if not items:
                raise ValueError('No mitochondria at/above min-mito-px; check mask and --min-mito-px')
            out_dir.mkdir(parents=True,exist_ok=True)
            write_csv(out_csv,items,PRIMARY_FIELDS)
            all_rows.extend(items)
            summary=summarize_image(items,group,image_file,mouse_id,nm)
            image_rows.append(summary)
            print(f'  {len(items)} mitochondria; {summary["n_cristae_positive_mito"]} with predicted cristae',flush=True)
        except Exception as e:
            print(f'  ERROR: {e}',flush=True)
            traceback.print_exc()
            errors.append(dict(group=group,image=image_file,error=repr(e)))
    write_csv(a.output/'all_per_mito_cristae_extended.csv',all_rows,PRIMARY_FIELDS)
    write_csv(a.output/'per_image_cristae_summary.csv',image_rows,IMAGE_FIELDS)
    if a.sample_map:
        by_mouse=defaultdict(list)
        for v in image_rows:by_mouse[(v['group'],v['mouse_id'])].append(v)
        mouse_rows=[summarize_mouse(records,g,mouse) for (g,mouse),records in sorted(by_mouse.items())]
        write_csv(a.output/'per_mouse_cristae_summary.csv',mouse_rows,MOUSE_FIELDS)
    write_csv(a.output/'morphology_errors.csv',errors,['group','image','error'])
    print(f'Extended analysis: {len(all_rows)} mitochondria, {len(image_rows)} images, {len(errors)} errors.\nOutput: {a.output}',flush=True)
    return int(bool(errors))


if __name__ == '__main__':
    raise SystemExit(main())
