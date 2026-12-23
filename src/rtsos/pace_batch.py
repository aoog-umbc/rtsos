"""Predictable standalone PACE batch filenames and provenance records.

The case list owns the IDs: never derive them from floating-point settings or
automatically allocate a new ID when an existing case is encountered.
"""

from contextlib import contextmanager
import csv
import hashlib
import json
import math
from numbers import Integral
import os
from pathlib import Path
import re
import tempfile

import numpy as np
import xarray as xr

from .pace_input import (
    NAMED_INPUT_FORMATS, embed_land_spectrum, prepare_pace_input, write_hdf5_input,
    namelist_input_files, external_land_spectrum,
)


_PROVENANCE = frozenset({
    "Batch_ID", "Case_ID", "Input_File", "OUTFILE", "Config_SHA256", "Case_Description",
})
_COLUMNS = (
    "batch_id", "case_id", "input_file", "output_file", "config_sha256",
    "wind_speed_m_s", "wind_direction_deg", "fwc_mode", "fwc_requested", "simulator_version",
)


def _identifier(value, name):
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a nonnegative integer or a filename-safe string")
    if isinstance(value, Integral):
        if value < 0:
            raise ValueError(f"{name} must be nonnegative")
        value = str(value)
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", value):
        raise ValueError(f"{name} must contain 1–64 letters, digits, underscores or hyphens")
    return value


def case_filenames(batch_id, case_id, input_format="h5"):
    """Return predictable input/output basenames; numeric case IDs use six digits."""
    batch = _identifier(batch_id, "batch_id")
    case = _identifier(case_id, "case_id")
    if case.isdigit():
        case = case.zfill(6)
    fmt = input_format.lower().lstrip(".")
    if fmt not in NAMED_INPUT_FORMATS:
        raise ValueError("Batch provenance requires named input: choose 'h5', 'nc', or 'nml'")
    stem = f"{batch}_{case}"
    return Path(f"input_ps_{stem}.{fmt}"), Path(f"output_ps_{stem}.h5")


def _json_value(value):
    if isinstance(value, list):
        return [_json_value(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return {"nonfinite_float": str(value)}
    return value


def configuration_sha256(scene):
    """Hash normalized input values, including a supplied simulator version label.

    Identity, destination and description fields are excluded.
    Land spectra are materialized before hashing, including external tables.
    Other auxiliary file contents and the executable are not checksummed.
    """
    if 'OCEAN_CASE_SELECT' in scene and scene.OCEAN_CASE_SELECT.item() < 0:
        scene = embed_land_spectrum(scene, validate_reference=True)
    values = {
        name: {"dims": list(variable.dims), "value": _json_value(np.asarray(variable).tolist())}
        for name, variable in sorted(scene.variables.items()) if name not in _PROVENANCE
    }
    serialized = json.dumps(values, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(serialized.encode("utf-8")).hexdigest()


@contextmanager
def _locked_manifest(path):
    # Lock the manifest itself and only append, so concurrent writers keep the
    # same inode locked. OS locks are released even if the writer exits early.
    with path.open("a+", newline="", encoding="utf-8") as stream:
        if os.name == "nt":
            import msvcrt
            stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl
            fcntl.flock(stream, fcntl.LOCK_EX)
        try:
            stream.seek(0)
            yield stream
        finally:
            if os.name == "nt":
                stream.seek(0)
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(stream, fcntl.LOCK_UN)


def write_batch_input(parameters, *, batch_id, case_id, input_format="h5",
                      output_dir=".", wind_vector=None, use_user_whitecap_fraction=None,
                      whitecap_fraction=None, description="", simulator_version="unrecorded"):
    """Write a named HDF5/NAMELIST scene and append its case to a locked CSV manifest.

    Identical cases may be reused without rewriting the input or duplicating a
    row. Reusing an ID for different settings or input formats raises an error.
    Existing solver outputs are never modified. simulator_version is an optional
    caller-supplied label for the executable that will be used, not auto-detected.
    """
    input_name, output_name = case_filenames(batch_id, case_id, input_format)
    batch = _identifier(batch_id, "batch_id")
    case = _identifier(case_id, "case_id")
    if case.isdigit():
        case = case.zfill(6)
    directory = Path(output_dir).resolve()
    input_path, output_path = directory / input_name, directory / output_name
    for path in (input_path, output_path):
        if len(str(path).encode("utf-8")) > 359:
            raise ValueError("PACE input/output paths must fit the solver's 360-byte filename buffer")
    if not isinstance(simulator_version, str) or not simulator_version or len(simulator_version.encode("utf-8")) > 359:
        raise ValueError("simulator_version must be a nonempty label shorter than 360 bytes")
    scene = prepare_pace_input(
        parameters, wind_vector=wind_vector,
        use_user_whitecap_fraction=use_user_whitecap_fraction, whitecap_fraction=whitecap_fraction,
    )
    scene = scene.assign_coords(Simulator_Version=simulator_version)
    checksum = configuration_sha256(scene)
    scene = scene.assign_coords(
        Batch_ID=batch, Case_ID=case, Input_File=str(input_path), OUTFILE=output_name.name,
        Config_SHA256=checksum, Case_Description=str(description),
    )
    ocean = scene.OCEAN_CASE_SELECT.item() >= 0
    prescribed = bool(scene.Use_User_Whitecap_Fraction.item())
    angle = float(scene.Wind_Direction.item())
    row = dict(zip(_COLUMNS, (
        batch, case, input_name.name, output_name.name, checksum,
        str(scene.Wind_Speed.item()) if ocean else "",
        str(angle) if ocean and not math.isnan(angle) else "",
        ("prescribed" if prescribed else "wind-derived") if ocean else "not-applicable",
        str(scene.Whitecap_Fraction.item()) if prescribed else "", simulator_version,
    )))
    directory.mkdir(parents=True, exist_ok=True)
    manifest = directory / f"manifest_{batch}.csv"
    with _locked_manifest(manifest) as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
        if reader.fieldnames is not None and tuple(reader.fieldnames) != _COLUMNS:
            raise ValueError(f"Unexpected manifest columns in {manifest}")
        matches = [item for item in rows if item["case_id"] == case]
        if len(matches) > 1 or (matches and matches[0] != row):
            raise ValueError(f"Case {batch}/{case} already has different settings; choose another case_id")
        if output_path.exists() and not matches:
            raise FileExistsError(f"Output exists without a matching manifest record: {output_path}")
        if input_path.suffix.lower() == '.nml':
            files = namelist_input_files(input_path, scene)
            if input_path.exists() and input_path.read_text(encoding='utf-8') != files[input_path]:
                # Earlier generators stored an absolute destination. Accept an
                # otherwise identical existing case, including its older comment
                # header, without rewriting the input. Compare all group contents.
                legacy = namelist_input_files(input_path, scene.assign_coords(OUTFILE=str(output_path)))
                actual = input_path.read_text(encoding='utf-8')
                body = actual.partition('&RTSOS_INPUT')[2]
                if body and body in (files[input_path].partition('&RTSOS_INPUT')[2],
                                     legacy[input_path].partition('&RTSOS_INPUT')[2]):
                    files[input_path] = actual
            # Include the readable land spectrum in the reuse checks.
            for path, text in files.items():
                if path.exists():
                    actual = path.read_text(encoding='utf-8')
                    # Spectrum headers are descriptive; older labels do not
                    # change the wavelength count or numerical data rows.
                    same_contents = (actual == text if path == input_path else
                                     actual.partition('\n')[2] == text.partition('\n')[2])
                    if not same_contents:
                        raise ValueError(f"Existing input differs from case {batch}/{case}; choose another case_id")
            for path, text in files.items():
                if path.exists():
                    continue
                descriptor, temporary = tempfile.mkstemp(prefix='.pace-input-', dir=directory)
                os.close(descriptor)
                try:
                    Path(temporary).write_text(text, encoding='utf-8')
                    os.link(temporary, path)
                finally:
                    Path(temporary).unlink(missing_ok=True)
        elif input_path.exists():
            existing = xr.load_dataset(input_path, engine="netcdf4")
            identities = ("Batch_ID", "Case_ID", "Input_File", "Config_SHA256")
            try:
                existing_checksum = configuration_sha256(existing)
            except (OSError, ValueError) as error:
                raise ValueError(f"Existing land input cannot be verified for case {batch}/{case}") from error
            existing_output = Path(existing.OUTFILE.item()) if 'OUTFILE' in existing else None
            if existing_output is not None and not existing_output.is_absolute():
                existing_output = input_path.parent / existing_output
            if (any(name not in existing or existing[name].item() != scene[name].item() for name in identities)
                    or existing_checksum != checksum or existing_output is None
                    or existing_output.resolve() != output_path):
                raise ValueError(f"Existing input differs from case {batch}/{case}; choose another case_id")
        else:
            stored, companions = external_land_spectrum(input_path, scene)
            # Publish the final-name spectrum first; never derive it from a temp file.
            for path, text in companions.items():
                if (path.exists() and path.read_text(encoding='utf-8').partition('\n')[2]
                        != text.partition('\n')[2]):
                    raise ValueError(f"Existing land spectrum differs from case {batch}/{case}")
            for path, text in companions.items():
                if path.exists():
                    continue
                descriptor, temporary = tempfile.mkstemp(prefix='.pace-input-', dir=directory)
                os.close(descriptor)
                try:
                    Path(temporary).write_text(text, encoding='utf-8')
                    os.link(temporary, path)
                finally:
                    Path(temporary).unlink(missing_ok=True)
            # Publish a complete input without ever replacing an existing file.
            descriptor, temporary = tempfile.mkstemp(prefix=".pace-input-", suffix=".h5", dir=directory)
            os.close(descriptor)
            try:
                write_hdf5_input(temporary, stored)
                os.link(temporary, input_path)
            finally:
                Path(temporary).unlink(missing_ok=True)
        if not matches:
            stream.seek(0, os.SEEK_END)
            writer = csv.DictWriter(stream, fieldnames=_COLUMNS)
            if stream.tell() == 0:
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            os.fsync(stream.fileno())
    return input_path, output_path
