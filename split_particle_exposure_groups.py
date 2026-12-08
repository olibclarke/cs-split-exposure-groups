#!/usr/bin/env python3
"""Reassign particle exposure groups by exposure order, alpha, ice thickness, or detector grid."""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path

try:
    import numpy as np
except ImportError:
    np = None  # Keep --help available before installing dependencies.


ICE_THICKNESS_FIELD = "ctf_stats/ice_thickness_rel"
MODES = {
    "exposure-index": "Contiguous blocks of micrographs in exposure order",
    "alpha": "Equal particle counts sorted by alignments3D/alpha",
    "detector-position": "Equal-area cells with approximately square shape",
    "micrograph-alpha": "Whole micrographs ranked by median particle alpha",
    "ice-thickness": "Whole micrographs ranked by relative ice thickness",
}
EXPERIMENTAL_MODES = frozenset(MODES) - {"exposure-index"}
EXPOSURE_INPUT_SLOTS = ("micrograph_blob", "movie_blob", "ctf", "ctf_stats")


class DefaultsRawFormatter(argparse.ArgumentDefaultsHelpFormatter,
                           argparse.RawDescriptionHelpFormatter):
    def _get_help_string(self, action):
        if action.default is None or isinstance(action.default, bool):
            return action.help
        return super()._get_help_string(action)


class ExposureSourceError(ValueError):
    pass


class UnmatchedMicrographsError(ValueError):
    pass


class PublicationInterrupted(Exception):
    pass


def ensure_prefix(value, prefix):
    value = str(value).strip().upper()
    if not value.startswith(prefix):
        value = prefix + value
    if not re.fullmatch(prefix + r"[1-9][0-9]*", value):
        raise ValueError(f"Invalid {prefix} UID: {value!r}")
    return value


def connect_cryosparc(path):
    try:
        from cryosparc.tools import CryoSPARC
    except ImportError as exc:
        raise RuntimeError("Install a CryoSPARC-matching cryosparc-tools package.") from exc
    info_path = Path(path).expanduser()
    try:
        data = json.loads(info_path.read_text(encoding="utf-8"))
    except (ValueError, OSError):
        raise RuntimeError(f"Could not read instance info JSON: {info_path}") from None
    if not isinstance(data, dict):
        raise RuntimeError(f"Instance info must be a JSON object: {info_path}")
    try:
        cs = CryoSPARC(**data)
        connected = cs.test_connection()
    except Exception:
        raise RuntimeError(f"Could not connect to CryoSPARC. Check credentials and server in {info_path}.") from None
    if not connected:
        raise RuntimeError(f"Could not connect to CryoSPARC using {info_path}")
    return cs


def choose(label, rows):
    if not rows:
        raise ValueError(f"No choices available for {label}")
    for i, (key, title) in enumerate(rows, 1):
        print(f"  {i:>3}  {key:<24} {title}")
    while True:
        response = input(f"{label} (number or name): ").strip()
        # Numbered choices take precedence; UIDs include their prefix.
        if response.isdecimal() and 1 <= int(response) <= len(rows):
            return rows[int(response) - 1][0]
        matches = [key for key, _ in rows if key.casefold() == response.casefold()]
        if len(matches) == 1:
            return matches[0]
        print("Please enter one of the displayed numbers or names.")


def resolve_group(job, kind, requested=None, interactive=False):
    rows = [(name, str(getattr(output, "title", name)))
            for name, output in job.outputs.items() if output.type == kind]
    if not rows:
        raise ValueError(f"{job.uid} has no {kind} result groups.")
    if requested:
        if requested not in dict(rows):
            raise ValueError(f"{job.uid}: no {kind} group {requested!r}; choices: {list(dict(rows))}")
        return requested
    if len(rows) == 1:
        return rows[0][0]
    if interactive:
        return choose(f"Select {kind} result group on {job.uid}", rows)
    flag = "--particles-group" if kind == "particle" else "--micrographs-group"
    raise ValueError(f"{job.uid}: use {flag} to select {', '.join(dict(rows))}.")


def prompt_job(project, label, kind=None):
    while True:
        response = input(f"{label} job UID: ")
        try:
            uid = ensure_prefix(response, "J")
            job = project.find_job(uid)
        except Exception as exc:
            print(f"Could not select job: {exc}")
            continue
        if kind and not any(output.type == kind for output in job.outputs.values()):
            print(f"{uid} has no {kind} result groups. Choose another job.")
            continue
        return job


def load_particles(project_uid, source, group):
    print(f"Loading {project_uid}/{source.uid}:{group}", flush=True)
    return source.load_output(group)


def interactive_config(cs, args):
    print("\nExposure-group splitting — guided setup")
    if not args.project_uid:
        args.project_uid = choose("Project", [
            (p.uid, str(getattr(p, "title", ""))) for p in cs.find_projects()])
    args.project_uid = ensure_prefix(args.project_uid, "P")
    project = cs.find_project(args.project_uid)
    if not args.workspace_uid:
        args.workspace_uid = choose("Workspace", [
            (w.uid, str(getattr(w, "title", ""))) for w in project.find_workspaces()])
    args.workspace_uid = ensure_prefix(args.workspace_uid, "W")
    project.find_workspace(args.workspace_uid)
    source = (project.find_job(ensure_prefix(args.particles_job, "J"))
              if args.particles_job else prompt_job(project, "Source particles", "particle"))
    args.particles_job = source.uid
    args.particles_group = resolve_group(source, "particle", args.particles_group, True)
    if not args.mode:
        args.mode = choose("Split by", [
            (mode, f"[Experimental] {description}" if mode in EXPERIMENTAL_MODES else description)
            for mode, description in MODES.items()])
    particles = load_particles(args.project_uid, source, args.particles_group)
    if args.subdivide_existing is None:
        group_count = len(np.unique(scalar(particles, "ctf/exp_group_id", integer=True)))
        if group_count > 1:
            print(f"Input has {group_count:,} exposure groups. Replace pools them into one set before splitting. "
                  "Subdivide splits each group separately (--subdivide-existing on the CLI).")
    while args.subdivide_existing is None:
        response = input("Existing exposure groups: replace or subdivide? [replace]: ").strip().lower()
        if response in ("", "r", "replace"):
            args.subdivide_existing = False
        elif response in ("s", "subdivide"):
            args.subdivide_existing = True
        else:
            print("Enter replace or subdivide.")
    count_label = "Subgroups per existing exposure group" if args.subdivide_existing else "Number of groups"
    if args.mode == "detector-position":
        count_label += " (approximate for detector grid)"
    while args.n is None:
        response = input(f"{count_label}: ").strip()
        if response.isdecimal() and int(response) > 0:
            args.n = int(response)
        else:
            print("Enter a positive integer.")
    if needs_micrograph_group(args) and not args.micrographs_job and args.micrographs_group:
        args.micrographs_job = source.uid
    if args.mode == "ice-thickness" and not args.micrographs_job:
        exposure_groups = [name for name, out in source.outputs.items() if out.type == "exposure"]
        if exposure_groups:
            available = ", ".join(exposure_groups)
            use = input(f"Use an exposure group on {source.uid} ({available})? [Y/n]: ").strip().lower()
            if use in ("", "y", "yes"):
                args.micrographs_job = source.uid
        if not args.micrographs_job:
            args.micrographs_job = prompt_job(project, "Micrographs (provides relative ice thickness)", "exposure").uid
    if args.micrographs_job:
        micro_job = project.find_job(ensure_prefix(args.micrographs_job, "J"))
        args.micrographs_group = resolve_group(micro_job, "exposure", args.micrographs_group, True)
    return project, source, particles


def needs_micrograph_group(args):
    return args.mode == "ice-thickness" or (
        args.mode == "exposure-index" and not args.exposure_index_field)


def scalar(dataset, name, integer=False, rows=None):
    if name not in dataset.fields():
        raise ValueError(f"Missing field {name!r}. Available fields: {', '.join(dataset.fields())}")
    values = np.asarray(dataset[name])
    if values.ndim != 1 or values.dtype.kind not in ("iu" if integer else "iuf"):
        raise ValueError(f"{name} must be a numeric scalar column" + (" of integers" if integer else ""))
    if rows is not None:
        values = values[rows]
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{name} contains non-finite values")
    return values


def balanced_sizes(count, n):
    if n < 1 or n > count:
        raise ValueError(f"Cannot split {count} items into {n} nonempty groups")
    sizes = np.full(n, count // n, dtype=np.int64)
    sizes[:count % n] += 1
    return sizes


def balanced_labels(order, n):
    sizes = balanced_sizes(len(order), n)
    result = np.empty(len(order), dtype=np.int64)
    result[order] = np.repeat(np.arange(n, dtype=np.int64), sizes)
    return result


def exposure_uids(dataset, field):
    values = scalar(dataset, field, integer=True)
    if values.dtype.kind == "i" and np.any(values < 0):
        raise ValueError(f"{field} contains negative UIDs")
    # NumPy may promote mixed signed and unsigned UID arrays to float during
    # searchsorted, collapsing adjacent large integer IDs.
    return values.astype(np.uint64, copy=False)


def alpha_groups(particles, n):
    alpha = scalar(particles, "alignments3D/alpha")
    if n > 1 and np.all(alpha == alpha[0]):
        raise ValueError("All particles have the same alignments3D/alpha. Use alpha values from a refinement "
                         "with fitted particle scales, or choose another split mode.")
    uid = scalar(particles, "uid", integer=True)
    groups = balanced_labels(np.lexsort((uid, alpha)), n)
    return groups, {"basis": "alignments3D/alpha", "tie_break": "particle UID",
                    "note": "Equal alpha values can straddle group boundaries."}


def match_micrograph_rows(micrographs, unique_uid):
    """Index matching exposure rows, with -1 for each absent UID."""
    source_uid = exposure_uids(micrographs, "uid")
    source_order = np.argsort(source_uid)
    sorted_uid = source_uid[source_order]
    if np.any(sorted_uid[1:] == sorted_uid[:-1]):
        raise ValueError("Micrograph input contains duplicate UIDs")
    positions = np.searchsorted(sorted_uid, unique_uid)
    valid = positions < len(sorted_uid)
    valid[valid] = sorted_uid[positions[valid]] == unique_uid[valid]
    rows = np.full(len(unique_uid), -1, dtype=np.int64)
    rows[valid] = source_order[positions[valid]]
    return rows


def order_input_sources(input_group):
    """Follow the slots that carry micrograph identities or exposure images."""
    priority = ("location", "blob") if input_group.type == "particle" else ("micrograph_blob", "movie_blob")
    for connection in input_group.connections:
        endpoint = (connection.job_uid, connection.output)
        results = getattr(connection, "results", ()) or ()
        for slot in priority:
            sources = {(result.job_uid, result.output, result.version) for result in results
                       if result.name == slot}
            if not sources:
                continue
            if len(sources) != 1 or next(iter(sources))[2] != "F":
                raise ExposureSourceError(
                    f"The {slot} connection on {connection.job_uid}:{connection.output} has an ambiguous "
                    "source or a pinned version. Choose --micrographs-job and --micrographs-group explicitly, "
                    "or supply a saved --exposure-index-field.")
            uid, group, _ = sources.pop()
            endpoint = (uid, group)
            break
        if all(endpoint):
            yield endpoint


def find_upstream_exposures(project, source, particle_group, particles):
    """Find the nearest fully matched exposure result along connected inputs."""
    uids = np.unique(exposure_uids(particles, "location/micrograph_uid"))
    pending = {(source.uid, particle_group)}
    visited = set()
    jobs = {source.uid: source}
    unavailable = set()
    while pending:
        matches = []
        next_level = set()
        order_error = None
        for uid, group in sorted(pending - visited):
            visited.add((uid, group))
            if uid not in jobs:
                try:
                    jobs[uid] = project.find_job(uid)
                except Exception:
                    jobs[uid] = None
                    unavailable.add(uid)
            job = jobs[uid]
            output = job.outputs.get(group) if job is not None else None
            if output is None or output.type not in ("particle", "exposure"):
                continue
            if output.type == "exposure":
                try:
                    dataset = job.load_output(group)
                    rows = match_micrograph_rows(dataset, uids)
                except Exception:
                    unavailable.add(f"{uid}:{group}")
                else:
                    if len(uids) and np.all(rows >= 0) and set(dataset.prefixes()) & set(EXPOSURE_INPUT_SLOTS):
                        matches.append((job, group, dataset, np.argsort(rows)))
            else:
                next_level.update((uid, name) for name, result in job.outputs.items()
                                  if result.type == "exposure")

            passthrough = getattr(output, "passthrough", None)
            for name, input_group in (getattr(job, "inputs", {}) or {}).items():
                direct_exposures = input_group.type == "exposure" and output.type == "particle"
                same_material = input_group.type == output.type and (not passthrough or name == passthrough)
                if direct_exposures or same_material:
                    try:
                        next_level.update(order_input_sources(input_group))
                    except ExposureSourceError as exc:
                        order_error = exc
        if matches:
            job, group, dataset, order = matches[0]
            if any(not np.array_equal(order, other[3]) for other in matches[1:]):
                choices = ", ".join(f"{candidate.uid}:{name}" for candidate, name, _, _ in matches)
                raise ExposureSourceError(
                    f"Matching exposure groups have different row order ({choices}). "
                    "Choose --micrographs-job and --micrographs-group explicitly.")
            return job, group, dataset
        if order_error:
            raise order_error
        pending = next_level - visited
    skipped = f" Could not use: {', '.join(sorted(unavailable))}." if unavailable else ""
    raise ExposureSourceError(
        "No exposure group in the particle job lineage matched every micrograph UID. "
        "Supply --micrographs-job and, if needed, --micrographs-group."
        f"{skipped}")


def particle_exposure_indices(particles, field, inverse):
    particle_index = scalar(particles, field)
    order = np.argsort(inverse, kind="stable")
    boundaries = np.r_[0, np.flatnonzero(np.diff(inverse[order])) + 1]
    ordered_index = particle_index[order]
    low = np.minimum.reduceat(ordered_index, boundaries)
    high = np.maximum.reduceat(ordered_index, boundaries)
    if not np.array_equal(low, high):
        raise ValueError(f"{field} is inconsistent within a micrograph")
    return low


def exposure_groups(particles, n, micrographs=None, field=None, unmatched="error"):
    mic_uid = exposure_uids(particles, "location/micrograph_uid")
    unique_uid, inverse, counts = np.unique(mic_uid, return_inverse=True, return_counts=True)
    matched = np.ones(len(unique_uid), dtype=bool)
    if micrographs is None:
        if not field:
            raise ValueError("Exposure-index mode needs a micrograph group, or --exposure-index-field on particles.")
        # All particles from the same exposure must have the same index.
        index = particle_exposure_indices(particles, field, inverse)
        basis = f"particle field {field}"
    else:
        rows = match_micrograph_rows(micrographs, unique_uid)
        matched = rows >= 0
        if not matched.any():
            raise ValueError("None of the particle micrograph UIDs match the selected input. "
                             "Choose a different micrograph result group.")
        matched_count = np.count_nonzero(matched)
        if matched_count < n:
            raise ValueError(f"Only {matched_count:,} micrographs match the selected input. "
                             f"Use at most {matched_count:,} groups or select a more complete input.")
        if not matched.all() and unmatched != "separate":
            raise UnmatchedMicrographsError(
                f"{np.count_nonzero(~matched):,} of {len(unique_uid):,} particle micrographs "
                f"({counts[~matched].sum():,} particles) are absent from the micrograph input.")
        rows = rows[matched]
        index = scalar(micrographs, field, rows=rows) if field else rows
        basis = f"micrograph field {field}" if field else "supplied micrograph dataset row order (zero-based)"
    order = np.lexsort((unique_uid[matched], index))
    sizes = balanced_sizes(len(order), n)
    labels = np.full(len(unique_uid), n, dtype=np.int64)
    labels[np.flatnonzero(matched)[order]] = np.repeat(np.arange(n, dtype=np.int64), sizes)
    ends = np.cumsum(sizes)
    sorted_index = index[order]
    details = {"basis": basis, "represented_micrographs": len(unique_uid),
               "group_micrograph_counts": sizes.tolist(),
               "group_exposure_index_ranges": [[lo.item(), hi.item()] for lo, hi in
                                               zip(sorted_index[ends - sizes], sorted_index[ends - 1])],
               "note": "Contiguous blocks with equal micrograph counts; particle counts may differ."}
    if not matched.all():
        details.update(matched_micrographs=int(np.count_nonzero(matched)),
                       unmatched_micrographs=int(np.count_nonzero(~matched)),
                       unmatched_particles=int(counts[~matched].sum()),
                       unmatched_group_id=n)
    return labels[inverse], details


def weighted_micrograph_cuts(counts, n):
    """Place each boundary near its target particle quantile without splitting exposures."""
    cumulative = np.r_[0, np.cumsum(counts, dtype=np.int64)]
    cuts = [0]
    for group in range(1, n):
        target = int(cumulative[-1]) * group / n
        # Reserve one micrograph for each remaining group.
        lower = cuts[-1] + 1
        upper = len(counts) - (n - group)
        right = min(upper, max(lower, int(np.searchsorted(cumulative, target))))
        left = max(lower, right - 1)
        cuts.append(min((left, right), key=lambda cut: abs(int(cumulative[cut]) - target)))
    return np.array([*cuts, len(counts)], dtype=np.int64)


def micrograph_stat_groups(particles, n, micrographs=None, ice_field=None):
    unique_uid, inverse, counts = np.unique(
        exposure_uids(particles, "location/micrograph_uid"), return_inverse=True, return_counts=True)
    if n < 1 or n > len(unique_uid):
        raise ValueError(f"Cannot split {len(unique_uid)} represented micrographs into {n} nonempty groups")
    if ice_field is None:
        alpha = scalar(particles, "alignments3D/alpha")
        ranked_particles = np.lexsort((alpha, inverse))
        starts = np.cumsum(counts) - counts
        lower = alpha[ranked_particles[starts + (counts - 1) // 2]].astype(np.float64)
        upper = alpha[ranked_particles[starts + counts // 2]].astype(np.float64)
        statistic = lower * 0.5 + upper * 0.5
        basis = "median alignments3D/alpha per micrograph"
    else:
        if micrographs is None:
            raise ValueError("Ice-thickness mode needs a matching CTF-estimated micrograph group")
        rows = match_micrograph_rows(micrographs, unique_uid)
        if np.any(rows < 0):
            raise ValueError(f"{np.count_nonzero(rows < 0):,} particle micrograph UIDs are absent "
                             "from the micrograph input")
        if ice_field not in micrographs.fields():
            raise ValueError(f"Micrographs lack {ice_field!r}. Select a Patch CTF Estimation output "
                             "or supply --ice-thickness-field for an alternate numeric column.")
        statistic = scalar(micrographs, ice_field, rows=rows)
        if ice_field == ICE_THICKNESS_FIELD:
            invalid = int(np.count_nonzero(statistic <= 0))
            if invalid:
                raise ValueError(f"{invalid} matched micrographs have nonpositive {ice_field} scores. "
                                 "Use a micrograph result with valid Patch CTF Estimation scores.")
        basis = f"micrograph field {ice_field}"
    order = np.lexsort((unique_uid, statistic))
    ranked = statistic[order]
    if n > 1 and ranked[0] == ranked[-1]:
        raise ValueError(f"All represented micrographs have the same {basis} value. "
                         "No meaningful split into multiple groups is possible.")
    cuts = weighted_micrograph_cuts(counts[order], n)
    sizes = np.diff(cuts)
    labels = np.empty(len(order), dtype=np.int64)
    labels[order] = np.repeat(np.arange(n, dtype=np.int64), sizes)
    boundaries = cuts[1:-1]
    return labels[inverse], {
        "basis": basis,
        "represented_micrographs": len(unique_uid),
        "group_micrograph_counts": sizes.tolist(),
        "group_statistic_ranges": [[lo.item(), hi.item()]
                                   for lo, hi in zip(ranked[cuts[:-1]], ranked[cuts[1:] - 1])],
        "boundaries_splitting_ties": int(np.count_nonzero(ranked[boundaries - 1] == ranked[boundaries])),
        "note": "Groups target equal particle counts without splitting micrographs. Ties use micrograph UID.",
    }


def choose_grid(n, aspect=1.0):
    """Choose nearby integer dimensions, preferring group count then cell shape."""
    if n < 1 or not math.isfinite(aspect) or aspect <= 0:
        raise ValueError("Group count and detector aspect ratio must be positive")
    if n > 2**53:
        raise ValueError("Detector grid size exceeds coordinate precision")
    ideal_x = math.sqrt(n) * math.sqrt(aspect)
    ideal_y = math.sqrt(n) / math.sqrt(aspect)
    xs = {max(1, min(n, int(v))) for v in (math.floor(ideal_x), math.ceil(ideal_x))}
    ys = {max(1, min(n, int(v))) for v in (math.floor(ideal_y), math.ceil(ideal_y))}
    log_aspect = math.log(aspect)

    def rank(cell):
        x, y = cell
        return abs(x * y - n), abs(log_aspect - (math.log(x) - math.log(y))), -x, y

    return min(((x, y) for x in xs for y in ys), key=rank)


def detector_groups(particles, n, aspect=None):
    x = scalar(particles, "location/center_x_frac").astype(np.float64, copy=False)
    y = scalar(particles, "location/center_y_frac").astype(np.float64, copy=False)
    if np.any((x < 0) | (x > 1) | (y < 0) | (y > 1)):
        raise ValueError("Detector coordinates must lie in [0, 1]")
    if aspect is None:
        # CryoSPARC image shapes use [height, width].
        if "location/micrograph_shape" in particles.fields():
            shape = np.asarray(particles["location/micrograph_shape"], dtype=float)
            if shape.shape != (len(x), 2) or not np.all(np.isfinite(shape)) or np.any(shape <= 0):
                raise ValueError("Invalid location/micrograph_shape; expected positive (height, width)")
            ratios = shape[:, 1] / shape[:, 0]
            aspect = float(np.median(ratios))
            if not np.allclose(ratios, aspect, rtol=0.01, atol=0):
                raise ValueError("Mixed detector aspect ratios; supply --detector-aspect explicitly")
        else:
            aspect = 1.0
            print("Detector shape unavailable: assuming square detector; override with --detector-aspect.")
    nx, ny = choose_grid(n, aspect)
    ix = np.minimum((x * nx).astype(np.int64), nx - 1)
    iy = np.minimum((y * ny).astype(np.int64), ny - 1)
    return iy * nx + ix, {"basis": "fractional detector position", "grid_x": nx, "grid_y": ny,
                         "detector_aspect": aspect, "grid_cells": nx * ny,
                         "note": "IDs increase across X, then Y; empty cells retain their IDs."}


def split_groups(particles, args, micrographs):
    if args.mode == "alpha":
        return alpha_groups(particles, args.n)
    if args.mode == "exposure-index":
        return exposure_groups(
            particles, args.n, micrographs, args.exposure_index_field, args.unmatched_micrographs)
    if args.mode == "micrograph-alpha":
        return micrograph_stat_groups(particles, args.n)
    if args.mode == "ice-thickness":
        return micrograph_stat_groups(
            particles, args.n, micrographs, args.ice_thickness_field or ICE_THICKNESS_FIELD)
    return detector_groups(particles, args.n, args.detector_aspect)


def group_particle_counts(labels, total, field_name):
    # Very sparse grids can have far more cells than particles.
    if total > max(4096, 2 * len(labels)):
        ids, counts = np.unique(labels, return_counts=True)
        return len(ids), {f"{field_name}_by_id": dict(zip(ids.tolist(), counts.tolist()))}
    counts = np.bincount(labels, minlength=total)
    return int(np.count_nonzero(counts)), {field_name: counts.tolist()}


def subdivide_groups(particles, old, args, micrographs):
    assignments = np.empty(len(old), dtype=np.int64)
    particle_order = np.argsort(old, kind="stable")
    sorted_ids = old[particle_order]
    starts = np.r_[0, np.flatnonzero(sorted_ids[1:] != sorted_ids[:-1]) + 1]
    ends = np.r_[starts[1:], len(particle_order)]
    if args.mode == "detector-position":
        # Use one physical grid for every parent, including its empty cells.
        detector_labels, grid = split_groups(particles, args, micrographs)
        details = dict(grid)
    else:
        # Keep only columns used for binning so each take() is cheap.
        fields = [] if args.mode == "alpha" else ["location/micrograph_uid"]
        if args.mode in ("alpha", "micrograph-alpha"):
            fields.append("alignments3D/alpha")
        if args.mode == "exposure-index" and micrographs is None and args.exposure_index_field:
            fields.append(args.exposure_index_field)
        metadata = particles.filter_fields(fields, copy=True)
        if len(starts) > 1 and args.mode == "exposure-index" and micrographs is None and args.exposure_index_field:
            # A saved exposure index must agree across parents as well.
            _, inverse = np.unique(exposure_uids(metadata, "location/micrograph_uid"), return_inverse=True)
            particle_exposure_indices(metadata, args.exposure_index_field, inverse)
        details = {}
    parents = []
    offset = 0
    for start, end in zip(starts, ends):
        parent_id = int(sorted_ids[start])
        rows = particle_order[start:end]
        if args.mode == "detector-position":
            labels, subgroup = detector_labels[rows], {"grid_cells": grid["grid_cells"]}
        else:
            try:
                labels, subgroup = split_groups(metadata.take(rows), args, micrographs)
            except UnmatchedMicrographsError as exc:
                raise UnmatchedMicrographsError(f"Existing exposure group {parent_id}: {exc}") from exc
            except ValueError as exc:
                raise ValueError(f"Existing exposure group {parent_id}: {exc}") from exc
        count = subgroup.get("grid_cells", int(labels.max()) + 1)
        if offset + count - 1 > min(np.iinfo(old.dtype).max, np.iinfo(np.int64).max):
            raise ValueError(f"Subgroup IDs exceed the capacity of {old.dtype}")
        assignments[rows] = labels + offset
        parent = {key: value for key, value in subgroup.items() if key not in ("basis", "note")}
        _, counts = group_particle_counts(labels, count, "subgroup_particle_counts")
        parent.update(existing_group_id=parent_id, first_subgroup_id=offset, subgroup_count=count, **counts)
        if "unmatched_group_id" in parent:
            parent["unmatched_group_id"] += offset
        parents.append(parent)
        offset += count
        if "basis" in subgroup:
            details.setdefault("basis", subgroup["basis"])
    details.update(group_policy="subdivide", requested_subgroups_per_parent=args.n,
                   parent_groups=parents)
    return assignments, details, offset


def assign_groups(particles, args, micrographs=None):
    uid = scalar(particles, "uid", integer=True)
    if not len(uid):
        raise ValueError("Input particle set is empty")
    if len(np.unique(uid)) != len(uid):
        raise ValueError("Input particle set contains duplicate UIDs")
    old = scalar(particles, "ctf/exp_group_id", integer=True)
    if args.subdivide_existing:
        groups, details, total = subdivide_groups(particles, old, args, micrographs)
    else:
        groups, details = split_groups(particles, args, micrographs)
        details["group_policy"] = "replace"
        total = details.get("grid_cells", int(groups.max()) + 1)
    if total - 1 > np.iinfo(old.dtype).max:
        raise ValueError(f"Group IDs exceed the capacity of {old.dtype}")
    occupied, counts = group_particle_counts(groups, total, "group_particle_counts")
    details.update(requested_groups=args.n, actual_groups=total,
                   occupied_groups=occupied, particles=len(uid),
                   previous_groups=len(np.unique(old)), mode=args.mode,
                   experimental_mode=args.mode in EXPERIMENTAL_MODES, **counts)
    return groups.astype(old.dtype), details


def build_parser():
    parser = argparse.ArgumentParser(
        add_help=False, formatter_class=DefaultsRawFormatter,
        description=__doc__,
        epilog="""Examples:
  python3 split_particle_exposure_groups.py
  python3 split_particle_exposure_groups.py P3 W2 --particles-job J42 --mode exposure-index -n 8
  python3 split_particle_exposure_groups.py P3 W2 --particles-job J42 --mode exposure-index --subdivide-existing -n 4

No arguments or just project/workspace starts guided setup.
Exposure order is the supplied micrograph dataset order, not UID or filename order.
Only ctf/exp_group_id is changed. No image files or project filesystem access are needed.""")
    parser.add_argument("-h", "--h", "--help", action="help", help="Show help and exit")
    parser.add_argument("project_uid", nargs="?", help="CryoSPARC project UID")
    parser.add_argument("workspace_uid", nargs="?", help="Workspace UID for the External job")
    parser.add_argument("--instance-info", default=str(Path.home() / "instance_info.json"),
                        help="CryoSPARC connection JSON")
    parser.add_argument("-i", "--interactive", action="store_true", help="Prompt for missing settings")
    parser.add_argument("--particles-job", help="Source particle job UID")
    parser.add_argument("--particles-group", help="Particle result group; auto-select only if unambiguous")
    experimental = ", ".join(mode for mode in MODES if mode in EXPERIMENTAL_MODES)
    parser.add_argument("--mode", choices=tuple(MODES),
                        help=f"Select a split mode. Experimental: {experimental}.")
    parser.add_argument("-n", "--num-groups", dest="n", type=int,
                        help="Group count, per parent when subdividing; approximate for detector-position")
    parser.add_argument("--subdivide-existing", action="store_true", default=None,
                        help="Split within each existing exposure group. Default: replace groups globally.")
    parser.add_argument("--micrographs-job", help="Explicit exposure job providing order or thickness")
    parser.add_argument("--micrographs-group", help="Exposure result group; auto-select only if unambiguous")
    parser.add_argument("--exposure-index-field",
                        help="Explicit scalar index field on micrographs if supplied, otherwise on particles")
    parser.add_argument("--unmatched-micrographs", choices=("error", "separate"),
                        help="Exposure-index mode: on unmatched UIDs, stop (default) or add an extra group")
    parser.add_argument("--ice-thickness-field", help=f"Numeric micrograph field for ice-thickness mode "
                                                     f"(defaults to {ICE_THICKNESS_FIELD})")
    parser.add_argument("--detector-aspect", type=float, help="Detector width/height; default from micrograph_shape or 1")
    parser.add_argument("--output-name", default="particles", help="Derived particle result group")
    parser.add_argument("--title", help="External job title")
    parser.add_argument("--dry-run", action="store_true", help="Load and summarize assignments without creating a job")
    return parser


def validate_args(args):
    if args.n is None or args.n < 1:
        raise ValueError("--num-groups must be positive")
    for attr in ("project_uid", "workspace_uid", "particles_job", "mode"):
        if not getattr(args, attr):
            raise ValueError(f"{attr} is required; use --interactive for guided setup")
    for attr, prefix in (("project_uid", "P"), ("workspace_uid", "W"),
                         ("particles_job", "J"), ("micrographs_job", "J")):
        if getattr(args, attr):
            setattr(args, attr, ensure_prefix(getattr(args, attr), prefix))
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", args.output_name):
        raise ValueError("--output-name must start with a letter and contain only letters, digits, underscores")
    if args.mode not in ("exposure-index", "ice-thickness") and (args.micrographs_job or args.micrographs_group):
        raise ValueError("Micrograph inputs apply only to exposure-index and ice-thickness modes")
    if args.mode != "exposure-index" and args.exposure_index_field:
        raise ValueError("--exposure-index-field applies only to exposure-index mode")
    if args.mode != "exposure-index" and args.unmatched_micrographs:
        raise ValueError("--unmatched-micrographs applies only to exposure-index mode")
    if args.mode != "ice-thickness" and args.ice_thickness_field:
        raise ValueError("--ice-thickness-field applies only to ice-thickness mode")
    if args.exposure_index_field and args.micrographs_group and not args.micrographs_job:
        raise ValueError("With --exposure-index-field, supply --micrographs-job to read a micrograph group")
    if args.detector_aspect is not None:
        if args.mode != "detector-position" or not math.isfinite(args.detector_aspect) or args.detector_aspect <= 0:
            raise ValueError("--detector-aspect must be positive and used with detector-position")


def particle_input_slots(source, group, particles):
    """Declare every loaded particle slot so the output can inherit it."""
    output = source.outputs[group]
    result_types = {slot.name: slot.dtype for slot in getattr(output, "slots", []) or []}
    result_types.update({result.name: result.dtype for result in getattr(output, "results", []) or []})
    standard = {"blob", "blob_small", "blob_train", "blob_fullres", "blob_train_ctf",
                "ctf", "location", "pick_stats", "motion", "alignments3D",
                "alignments3D_multi", "alignments2D", "ml_properties", "filament", "sym_expand"}
    slots = []
    for prefix in sorted(particles.prefixes()):
        dtype = result_types.get(prefix)
        if dtype:
            slots.append({"name": prefix, "dtype": dtype})
        elif prefix in standard:
            slots.append(prefix)
        else:
            raise ValueError(f"Cannot determine the datatype of input slot {prefix!r} "
                             f"from {source.uid}:{group}")
    return slots


def verify_output(saved, particles, groups):
    expected_uid = np.asarray(particles["uid"])
    saved_uid = scalar(saved, "uid", integer=True)
    order = saved_order = slice(None)
    if not np.array_equal(saved_uid, expected_uid):
        order = np.argsort(expected_uid)
        saved_order = np.argsort(saved_uid)
        if not np.array_equal(saved_uid[saved_order], expected_uid[order]):
            raise RuntimeError("Saved output particle UIDs differ from input")
    missing = set(particles.fields()) - set(saved.fields())
    if missing:
        raise RuntimeError(f"Saved output is missing fields: {sorted(missing)}")
    for field in particles.fields():
        if field == "uid":
            continue
        expected = groups if field == "ctf/exp_group_id" else np.asarray(particles[field])
        actual = np.asarray(saved[field])[saved_order]
        if not np.array_equal(actual, expected[order], equal_nan=expected.dtype.kind in "fc"):
            raise RuntimeError(f"Saved field differs from expected: {field}")


def replacement_warning(details):
    count = details["previous_groups"]
    if details["group_policy"] == "replace" and count > 1:
        return (f"Replacing {count:,} existing exposure groups in the output with a global split. "
                "Use --subdivide-existing to split each input group separately.")
    return None


def save_result(project, source, particles, args, groups, details, micro_job=None):
    input_slots = particle_input_slots(source, args.particles_group, particles)
    # Copy the complete CTF slot so refined CTF parameters survive the slot override.
    derived = particles.filter_prefixes(["ctf"], copy=True)
    derived["ctf/exp_group_id"][:] = groups
    action = "Subdivide" if args.subdivide_existing else "Split"
    title = f"{action} exposure groups: {args.mode} ({details['actual_groups']})"
    if details["experimental_mode"]:
        title = f"[Experimental] {title}"
    external = project.create_external_job(workspace_uid=args.workspace_uid, title=args.title or title)
    endpoint = f"{args.project_uid}/{external.uid}:{args.output_name}"
    print(f"External output: {endpoint}", flush=True)
    with external.run():
        try:
            external.add_input(type="particle", name="input_particles", min=1, max=1, slots=input_slots)
            if external.connect("input_particles", source.uid, args.particles_group) is False:
                raise RuntimeError(f"Could not connect {source.uid}:{args.particles_group} to {endpoint}")
            if micro_job is not None:
                slots = [name for name in EXPOSURE_INPUT_SLOTS if name in details["micrograph_slots"]]
                if not slots:
                    raise ValueError("Micrograph group has no supported exposure slot for provenance")
                external.add_input(type="exposure", name="input_micrographs", min=1, max=1, slots=slots)
                if external.connect("input_micrographs", micro_job.uid, args.micrographs_group) is False:
                    raise RuntimeError(f"Could not connect {micro_job.uid}:{args.micrographs_group} to {endpoint}")
            external.add_output(type="particle", name=args.output_name, slots=["ctf"], passthrough="input_particles")
            external.log(f"Source: {args.project_uid}/{source.uid}:{args.particles_group}")
            if details["experimental_mode"]:
                external.log(f"Experimental split mode: {args.mode}.", level="warning")
            warning = replacement_warning(details)
            if warning:
                external.log(warning, level="warning")
            external.log(json.dumps(details, indent=2))
            external.save_output(args.output_name, derived)
        except KeyboardInterrupt as exc:
            # The Tools run() context only marks Exception subclasses as failures.
            raise PublicationInterrupted(f"Interrupted while publishing {endpoint}.") from exc
    # Passthrough fields are merged by CryoSPARC when run() finalizes the job.
    # Reload through a fresh controller only after that context has exited.
    try:
        saved = project.find_job(external.uid).load_output(args.output_name)
        verify_output(saved, particles, groups)
    except Exception as exc:
        raise RuntimeError(f"{endpoint} finalized, but read-back verification failed: {exc}") from exc
    print(f"Saved and verified {endpoint}", flush=True)
    try:
        external.log("Verified all particle UIDs, assigned group IDs, and unchanged particle metadata.")
    except Exception as exc:
        print(f"{endpoint}: Could not log successful verification: {exc}", file=sys.stderr)


def main(argv=None):
    parser = build_parser()
    argv = sys.argv[1:] if argv is None else argv
    args = parser.parse_args(argv)
    args.interactive = args.interactive or not argv or (
        args.particles_job is None and args.mode is None and args.n is None)
    if not args.interactive:
        try:
            validate_args(args)
        except ValueError as exc:
            parser.error(str(exc))
    if np is None:
        raise RuntimeError("NumPy is required. Install numpy and a server-matching cryosparc-tools package.")
    cs = connect_cryosparc(args.instance_info)
    if args.interactive:
        project, source, particles = interactive_config(cs, args)
        validate_args(args)
    else:
        project = cs.find_project(args.project_uid)
        project.find_workspace(args.workspace_uid)
        source = project.find_job(args.particles_job)
        args.particles_group = resolve_group(source, "particle", args.particles_group)
        particles = load_particles(args.project_uid, source, args.particles_group)
    if args.mode in EXPERIMENTAL_MODES:
        print(f"Experimental split mode: {args.mode}.", file=sys.stderr, flush=True)
    micro_job = None
    micrographs = None
    if args.mode in ("exposure-index", "ice-thickness"):
        if args.micrographs_job:
            micro_job = project.find_job(args.micrographs_job)
        elif args.mode == "exposure-index" and needs_micrograph_group(args) and not args.micrographs_group:
            print("Looking for a matching exposure result in the particle job lineage...", flush=True)
            try:
                micro_job, args.micrographs_group, micrographs = find_upstream_exposures(
                    project, source, args.particles_group, particles)
            except ExposureSourceError as exc:
                if not args.interactive:
                    raise
                print(exc)
                micro_job = prompt_job(project, "Micrographs (provides exposure order)", "exposure")
        elif needs_micrograph_group(args):
            if not any(output.type == "exposure" for output in source.outputs.values()):
                raise ValueError("No passthrough exposure group on the particle job; supply --micrographs-job.")
            micro_job = source
        if micro_job is not None and micrographs is None:
            args.micrographs_group = resolve_group(
                micro_job, "exposure", args.micrographs_group, args.interactive)
            micrographs = micro_job.load_output(args.micrographs_group)
        if micro_job is not None:
            print(f"Using micrographs from {args.project_uid}/{micro_job.uid}:{args.micrographs_group}", flush=True)
    try:
        groups, details = assign_groups(particles, args, micrographs)
    except UnmatchedMicrographsError as exc:
        if args.interactive and args.unmatched_micrographs is None:
            print(exc)
            extra_group = ("Keep their particles in an extra subgroup within each affected input group."
                           if args.subdivide_existing else f"Keep their particles in extra group ID {args.n}")
            action = choose("Handle unmatched micrographs", [
                ("separate", extra_group),
                ("cancel", "Stop and choose a more complete micrograph result")])
            if action == "cancel":
                return
            args.unmatched_micrographs = "separate"
            groups, details = assign_groups(particles, args, micrographs)
        else:
            raise ValueError(f"{exc} Choose a more complete result or use --unmatched-micrographs separate.") from exc
    if micrographs is not None:
        details["micrograph_source"] = f"{micro_job.uid}:{args.micrographs_group}"
        details["micrograph_slots"] = list(micrographs.prefixes())
        if not set(details["micrograph_slots"]) & set(EXPOSURE_INPUT_SLOTS):
            raise ValueError("Micrograph group has no supported exposure slot")
    if args.dry_run:
        particle_input_slots(source, args.particles_group, particles)
    warning = replacement_warning(details)
    if warning:
        print(f"Warning: {warning}", file=sys.stderr, flush=True)
    print(json.dumps(details, indent=2), flush=True)
    if args.dry_run:
        print("Dry run complete; no External job created.")
        return
    save_result(project, source, particles, args, groups, details, micro_job)


if __name__ == "__main__":
    try:
        main()
    except PublicationInterrupted as exc:
        print(exc, file=sys.stderr)
        sys.exit(130)
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)
    except (KeyboardInterrupt, EOFError):
        print("\nStopped.", file=sys.stderr)
        sys.exit(130)
