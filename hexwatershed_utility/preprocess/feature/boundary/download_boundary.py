import json
import logging
import os
import shutil
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, Optional, Union

from pyearth.gis.gdal.gdal_vector_format_support import get_vector_driver_from_filename

logger = logging.getLogger(__name__)

URL_WORLD_DEFAULT = (
    "https://services.arcgis.com/P3ePLMYs2RVChkJx/ArcGIS/rest/services/"
    "World_Countries_(Generalized)/FeatureServer/0/query"
)

URL_CONUS_DEFAULT = (
    "https://services1.arcgis.com/cRvLdSPAsRupRo7I/arcgis/rest/services/"
    "US_State_Boundaries_(CONUS)/FeatureServer/0/query"
)


def _format_srs_arg(out_sr: Optional[Union[int, str]]) -> Optional[str]:
    """Normalize an ``out_sr`` value (int EPSG code or string) into a GDAL SRS string."""
    if out_sr is None:
        return None
    if isinstance(out_sr, int):
        return f"EPSG:{out_sr}"
    sr_text = str(out_sr).strip()
    if not sr_text:
        return None
    if sr_text.isdigit():
        return f"EPSG:{sr_text}"
    return sr_text


def _write_boundary(
    geojson: dict[str, Any],
    output_path: Path,
    driver: Any,
    out_sr: Optional[Union[int, str]] = 4326,
) -> None:
    """Write a GeoJSON FeatureCollection to ``output_path`` in any supported vector format."""
    driver_name = driver.GetName()

    if driver_name == "GeoJSON":
        with output_path.open("w", encoding="utf-8") as file:
            json.dump(geojson, file, ensure_ascii=False)
        return

    from osgeo import gdal

    if output_path.exists():
        if output_path.is_dir():
            shutil.rmtree(output_path)
        else:
            try:
                driver.DeleteDataSource(str(output_path))
            except Exception:
                if output_path.exists():
                    output_path.unlink()

    layer_name = output_path.stem or "boundary"
    options: list[str] = ["-nln", layer_name]

    srs_arg = _format_srs_arg(out_sr)
    if srs_arg is not None:
        options.extend(["-a_srs", srs_arg])

    if driver_name == "OpenFileGDB":
        options.extend(["-nlt", "MULTIPOLYGON"])
    elif geojson.get("features"):
        options.extend(["-nlt", "PROMOTE_TO_MULTI"])

    vsi_path = f"/vsimem/download_boundary_{os.getpid()}_{id(geojson)}.geojson"
    gdal.FileFromMemBuffer(vsi_path, json.dumps(geojson, ensure_ascii=False).encode("utf-8"))
    target = None
    try:
        target = gdal.VectorTranslate(
            str(output_path),
            vsi_path,
            format=driver_name,
            options=options,
        )
        if target is None:
            raise RuntimeError(f"Failed to write boundary as {driver_name}: {output_path}")
        target.FlushCache()
    finally:
        target = None
        gdal.Unlink(vsi_path)


def download_boundary(
    url: Optional[str] = None,
    filename_out: Union[str, os.PathLike[str]] = "boundary.geojson",
    where: str = "1=1",
    out_fields: str = "*",
    timeout: Union[float, tuple[float, float]] = 60,
    *,
    out_sr: Optional[Union[int, str]] = 4326,
    bbox: Optional[Sequence[float]] = None,
    bbox_sr: Optional[Union[int, str]] = None,
    result_record_count: int = 2000,
    max_records: Optional[int] = None,
    session: Optional[Any] = None,
    query_params: Optional[Mapping[str, Any]] = None,
) -> str:
    """Download boundaries from an ArcGIS REST query endpoint to any supported vector file.

    The output vector driver is resolved automatically from ``filename_out`` via
    ``get_vector_driver_from_filename`` (e.g. ``.geojson``, ``.gpkg``, ``.shp``,
    ``.fgb``, ``.parquet``, ``.kml``, ``.sqlite``, ``.gdb``).

    Parameters
    ----------
    url : str, optional
        ArcGIS REST ``FeatureServer``/``MapServer`` query URL. Defaults to
        ``URL_CONUS_DEFAULT`` when omitted.
    filename_out : path-like, default ``"boundary.geojson"``
        Destination vector file path; format is inferred from its file extension.
    where : str, default ``"1=1"``
        ArcGIS SQL ``where`` filter expression.
    out_fields : str, default ``"*"``
        Comma-separated attribute fields to return.
    timeout : float or (float, float), default 60
        HTTP connect/read timeout in seconds.
    out_sr : int or str, optional, default 4326
        Output spatial reference (e.g. ``4326`` for WGS84).
    bbox : sequence of 4 numbers, optional
        Spatial filter bounding box ``[xmin, ymin, xmax, ymax]``.
    bbox_sr : int or str, optional
        Spatial reference of ``bbox``.
    result_record_count : int, default 2000
        Maximum records requested per ArcGIS page.
    max_records : int, optional
        Optional total record limit across pages.
    session : requests.Session, optional
        Reusable HTTP session object supporting ``.get(...)``.
    query_params : mapping, optional
        Additional ArcGIS REST query parameters.

    Returns
    -------
    str
        Path to the saved vector file.
    """
    endpoint = url if url is not None else URL_CONUS_DEFAULT

    if not isinstance(endpoint, str) or not endpoint.strip():
        raise ValueError("url must be a non-empty string")
    if not isinstance(where, str) or not where.strip():
        raise ValueError("where must be a non-empty string")
    if result_record_count <= 0:
        raise ValueError("result_record_count must be greater than zero")
    if max_records is not None and max_records < 0:
        raise ValueError("max_records cannot be negative")
    if bbox is not None:
        if len(bbox) != 4:
            raise ValueError("bbox must contain exactly four values: xmin, ymin, xmax, ymax")
        try:
            bbox_text = ",".join(str(float(value)) for value in bbox)
        except (TypeError, ValueError) as exc:
            raise ValueError("bbox values must be numeric") from exc
    else:
        bbox_text = None

    output_path = Path(filename_out)
    # Validate the output vector format before making any network request.
    output_driver = get_vector_driver_from_filename(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if session is not None:
        http = session
    else:
        import requests

        http = requests

    params: dict[str, Any] = {
        "where": where,
        "outFields": out_fields,
        "f": "geojson",
        "resultOffset": 0,
        "resultRecordCount": result_record_count,
    }
    if out_sr is not None:
        params["outSR"] = out_sr
    if bbox_text is not None:
        params.update({"geometry": bbox_text, "geometryType": "esriGeometryEnvelope"})
        if bbox_sr is not None:
            params["inSR"] = bbox_sr
    if query_params:
        params.update(query_params)

    features: list[Any] = []
    properties: dict[str, Any] = {}

    logger.info("Querying boundary from: %s", endpoint)
    while True:
        if max_records is not None:
            params["resultRecordCount"] = min(
                result_record_count,
                max_records - len(features),
            )
            if params["resultRecordCount"] <= 0:
                break

        response = http.get(endpoint, params=params, timeout=timeout)
        status_code = getattr(response, "status_code", 0)
        if status_code != 200:
            detail = ""
            try:
                payload = response.json()
                if isinstance(payload, dict):
                    detail = str(payload.get("error", "") or payload.get("message", ""))
            except ValueError:
                detail = getattr(response, "text", "")
            suffix = f": {detail}" if detail else ""
            raise RuntimeError(
                f"Failed to download boundary. HTTP status code: {status_code}{suffix}"
            )

        try:
            data = response.json()
        except ValueError as exc:
            raise RuntimeError("Boundary service returned invalid JSON") from exc

        if not isinstance(data, dict):
            raise RuntimeError("Boundary service returned an unexpected JSON response")
        if "error" in data:
            raise RuntimeError(f"Boundary service error: {data['error']}")

        page_features = data.get("features")
        if page_features is not None:
            if not isinstance(page_features, list):
                raise RuntimeError("Boundary service returned invalid GeoJSON features")
            if max_records is None:
                features.extend(page_features)
            else:
                remaining = max_records - len(features)
                features.extend(page_features[:remaining])

        raw_props = data.get("properties")
        exceeded_limit = bool(
            data.get("exceededTransferLimit", False)
            or (isinstance(raw_props, dict) and raw_props.get("exceededTransferLimit", False))
        )

        if not properties:
            properties = {
                key: value
                for key, value in data.items()
                if key not in ("features", "type", "exceededTransferLimit")
            }
            if isinstance(properties.get("properties"), dict):
                cleaned_props = {
                    k: v
                    for k, v in properties["properties"].items()
                    if k != "exceededTransferLimit"
                }
                if cleaned_props:
                    properties["properties"] = cleaned_props
                else:
                    properties.pop("properties", None)

        if not exceeded_limit or not page_features:
            break

        old_offset = int(params["resultOffset"])
        params["resultOffset"] = old_offset + len(page_features)

    geojson: dict[str, Any] = {"type": "FeatureCollection", "features": features}
    if properties:
        geojson.update(properties)

    _write_boundary(geojson, output_path, output_driver, out_sr=out_sr)

    logger.info("Saved boundary (%s) to %s", output_driver.GetName(), output_path)
    return str(output_path)


def download_world_boundary(
    filename_out: Union[str, os.PathLike[str]] = "world_boundary.geojson",
    where: str = "1=1",
    out_fields: str = "*",
    timeout: Union[float, tuple[float, float]] = 60,
    **kwargs: Any,
) -> str:
    """Download generalized world-country boundaries to any supported vector file."""
    return download_boundary(
        url=URL_WORLD_DEFAULT,
        filename_out=filename_out,
        where=where,
        out_fields=out_fields,
        timeout=timeout,
        **kwargs,
    )


def download_conus_boundary(
    filename_out: Union[str, os.PathLike[str]] = "US_State_Boundaries_CONUS.geojson",
    where: str = "1=1",
    out_fields: str = "*",
    timeout: Union[float, tuple[float, float]] = 60,
    **kwargs: Any,
) -> str:
    """Download CONUS state boundaries to any supported vector file."""
    return download_boundary(
        url=URL_CONUS_DEFAULT,
        filename_out=filename_out,
        where=where,
        out_fields=out_fields,
        timeout=timeout,
        **kwargs,
    )
