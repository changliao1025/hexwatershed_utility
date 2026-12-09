import json
import logging
import os
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, Optional, Union

import requests

logger = logging.getLogger(__name__)

URL_CONUS_DEFAULT = (
    "https://services1.arcgis.com/cRvLdSPAsRupRo7I/arcgis/rest/services/"
    "US_State_Boundaries_(CONUS)/FeatureServer/0/query"
)
URL_WORLD_DEFAULT = (
    "https://services.arcgis.com/P3ePLMYs2RVChkJx/ArcGIS/rest/services/"
    "World_Countries_(Generalized)/FeatureServer/0/query"
)


def download_boundary(
    sUrl: Optional[str] = None,
    sFilename_geojson_out: Union[str, os.PathLike[str]] = "boundary.geojson",
    sWhere: str = "1=1",
    sOutFields: str = "*",
    timeout: Union[float, tuple[float, float]] = 60,
    *,
    url: Optional[str] = None,
    filename_geojson_out: Optional[Union[str, os.PathLike[str]]] = None,
    where: Optional[str] = None,
    out_fields: Optional[str] = None,
    out_sr: Optional[Union[int, str]] = 4326,
    bbox: Optional[Sequence[float]] = None,
    bbox_sr: Optional[Union[int, str]] = None,
    result_record_count: int = 2000,
    max_records: Optional[int] = None,
    session: Optional[requests.Session] = None,
    query_params: Optional[Mapping[str, Any]] = None,
) -> str:
    """Download boundaries from an ArcGIS REST query endpoint as GeoJSON.

    The function remains backward compatible with the original Hungarian-style
    arguments.  The endpoint can be regional or global; ``bbox`` and
    ``query_params`` allow any ArcGIS feature geometry or attribute query.

    Parameters
    ----------
    sUrl, url : str, optional
        ArcGIS REST ``FeatureServer``/``MapServer`` query URL.  If omitted,
        the CONUS states endpoint is used for backward compatibility.
    sFilename_geojson_out, filename_geojson_out : path-like
        Destination GeoJSON file.
    sWhere, where : str
        ArcGIS SQL ``where`` expression.
    sOutFields, out_fields : str
        Comma-separated fields to return.
    timeout : float or (float, float)
        Requests connect/read timeout.
    out_sr : int or str, optional
        Output spatial reference; 4326 is the default for GeoJSON/WGS84.
    bbox : sequence of 4 numbers, optional
        Bounding box ``[xmin, ymin, xmax, ymax]``.
    bbox_sr : int or str, optional
        Spatial reference of ``bbox``.
    result_record_count : int
        Maximum records requested per ArcGIS page.
    max_records : int, optional
        Optional total record limit.
    session : requests.Session, optional
        Reusable requests session.
    query_params : mapping, optional
        Additional ArcGIS query parameters.

    Returns
    -------
    str
        Path to the downloaded file.
    """
    endpoint = url or sUrl or URL_CONUS_DEFAULT
    output = filename_geojson_out or sFilename_geojson_out
    sql_where = where if where is not None else sWhere
    fields = out_fields if out_fields is not None else sOutFields

    if not isinstance(endpoint, str) or not endpoint.strip():
        raise ValueError("url must be a non-empty string")
    if not isinstance(sql_where, str) or not sql_where.strip():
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

    output_path = Path(output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    params: dict[str, Any] = {
        "where": sql_where,
        "outFields": fields,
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

    http = session or requests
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
            except (ValueError, requests.JSONDecodeError):
                detail = getattr(response, "text", "")
            suffix = f": {detail}" if detail else ""
            raise RuntimeError(
                f"Failed to download boundary. HTTP status code: {status_code}{suffix}"
            )

        try:
            data = response.json()
        except (ValueError, requests.JSONDecodeError) as exc:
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

        if not properties:
            properties = {
                key: value
                for key, value in data.items()
                if key not in ("features", "type")
            }

        exceeded_limit = bool(data.get("exceededTransferLimit", False))
        if not exceeded_limit:
            break
        if not page_features:
            break

        old_offset = int(params["resultOffset"])
        params["resultOffset"] = old_offset + len(page_features)

    geojson: dict[str, Any] = {"type": "FeatureCollection", "features": features}
    if properties:
        geojson.update(properties)

    with output_path.open("w", encoding="utf-8") as file:
        json.dump(geojson, file, ensure_ascii=False)

    logger.info("Saved boundary GeoJSON to %s", output_path)
    return str(output_path)


def download_world_boundary(
    sFilename_geojson_out: Union[str, os.PathLike[str]] = "world_boundary.geojson",
    sWhere: str = "1=1",
    sOutFields: str = "*",
    timeout: Union[float, tuple[float, float]] = 60,
    **kwargs: Any,
) -> str:
    """Convenience shortcut to download generalized world-country boundaries."""
    return download_boundary(
        sUrl=URL_WORLD_DEFAULT,
        sFilename_geojson_out=sFilename_geojson_out,
        sWhere=sWhere,
        sOutFields=sOutFields,
        timeout=timeout,
        **kwargs,
    )


def download_conus_boundary(
    sFilename_geojson_out: Union[str, os.PathLike[str]] = "US_State_Boundaries_CONUS.geojson",
    timeout: Union[float, tuple[float, float]] = 60,
    **kwargs: Any,
) -> str:
    """Convenience shortcut to download CONUS state boundaries."""
    return download_boundary(
        sUrl=URL_CONUS_DEFAULT,
        sFilename_geojson_out=sFilename_geojson_out,
        timeout=timeout,
        **kwargs,
    )
